"""Predict the change of dipole impedance from the field in the empty cube."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from ...bends import fields as far
from ...bends import rwg, sectors
from .model import assemble, electric

CENTER = (-0.075, 0.025, 0.155)
HALF_WIDTH = 0.04


def cube(order, *, center=CENTER, axes=(0,)):
    """Return nodes and signed weights for volume and translating faces."""
    x, w = np.polynomial.legendre.leggauss(order)
    x *= HALF_WIDTH
    w *= HALF_WIDTH
    points, weights = [], []
    for axis in (None, *axes):
        coords = [x, x, x]
        ws = [w, w, w]
        if axis is not None:
            coords[axis] = [-HALF_WIDTH, HALF_WIDTH]
            ws[axis] = [-1.0, 1.0]
        points.append(np.stack(np.meshgrid(*coords, indexing="ij"), axis=-1).reshape(-1, 3))
        weights.append(np.einsum("i,j,k->ijk", *ws).ravel())
    return np.vstack(points) + center, linalg.block_diag(*weights)


def prediction(m, currents, points, weights, *, order=6, chunk=128):
    """Each column is real or complex edge current normalized to a 1 A feed."""
    currents = np.asarray(currents).reshape(len(m.v), -1)
    g = np.empty((len(points), currents.shape[1]), complex)
    for start in range(0, len(points), chunk):
        sl = slice(start, start + chunk)
        e = (electric(m, points[sl], order=order) @ currents).reshape(-1, 3, currents.shape[1])
        g[sl] = (e * e).sum(axis=1)
    return -1j * (m.k / rwg.ETA) * (weights @ g)


def modes(m, around, n):
    """A common edge projection applied to the whole conductor equation."""
    tube = sectors.projection(m.bare().inc, around, n)
    p = sparse.block_diag((tube, sparse.eye(len(m.v) - m.nwire)), format="csr")
    z = p.T @ (m.Z @ p)
    return p @ linalg.solve(z, p.T @ m.v, assume_a="sym")


def driven(m, around, *, extra=False):
    """The omitted control suppresses only the field from plate to cube."""
    i = m.solve()
    result = {"bare": np.pad(m.bare().solve(), (0, len(i) - m.nwire)), "plate": i}
    if extra:
        for n in [0, 1]:
            result[f"angular{n}"] = modes(m, around, n)
    j = i.copy()
    j[m.nwire :] = 0.0
    result["omit"] = j
    return result


def power(m, i, order=10, degree=6):
    """Accepted and radiated power for the 1 V peak impressed field."""
    cells = (m.inc @ i).reshape(-1, 3)
    sources = rwg.elements(m.mesh, cells, degree=degree)
    theta, phi, weights = far.sphere(order)
    e = far.field(m.k, sources, theta, phi)
    return (m.v @ i).real / 2, far.norm2(e, weights) / (2 * rwg.ETA)


def observations(m, solutions, quad=8, field=7, **params):
    i = np.column_stack(list(solutions.values()))
    z = 1 / (m.v @ i)
    slopes = prediction(m, i * z, *cube(quad, axes=(0, 2)), order=field)
    for j, (label, a) in enumerate(solutions.items()):
        row = dict(**params, quad=quad, field=field, n=len(m.v), mode=label)
        if label != "omit":
            p, q = power(m, a)
            row.update(accepted_w=p, radiated_w=q, balance=q / p - 1)
        else:
            row.update(accepted_w="", radiated_w="", balance="")
        for key, val in zip(("Z", "S", "Tx", "Tz"), (z[j], *slopes[:, j]), strict=True):
            row[key + "_re"] = val.real
            row[key + "_im"] = val.imag
        yield row


def displacements(m, solutions):
    """Translate just the volume rule in x. Compare to the separate face integral."""
    cols = ("bare", "plate")
    i = np.column_stack([solutions[c] for c in cols])
    normalized = i / (m.v @ i)
    points, weights = cube(8, axes=())
    for h in (1.0e-3, 5.0e-4, 2.5e-4):
        plus, minus = (
            prediction(m, normalized, points + [d, 0, 0], weights, order=7)[0] for d in (h, -h)
        )
        for label, val in zip(cols, (plus - minus) / (2 * h), strict=True):
            yield dict(h_m=h, mode=label, Tx_re=val.real, Tx_im=val.imag)


ANCHOR = dict(level=2, around=12, plate=16, order=12, flip=False, graded=True)
REFINEMENTS = {
    "axial": dict(level=3),
    "polygon": dict(around=16),
    "plate": dict(plate=20),
    "diagonal": dict(flip=True),
    "assembly": dict(order=18),
    "source": dict(field=10),
    "volume": dict(quad=10),
}


def experiment():
    """Refine one dimension at a time on a common base, then vary two together."""
    metal = assemble(**ANCHOR)
    solutions = driven(metal, ANCHOR["around"])
    shifts = list(displacements(metal, solutions))
    rows = []
    for case in ("anchor", "source", "volume"):
        opts = ANCHOR | REFINEMENTS.get(case, {})
        rows.extend(observations(metal, solutions, case=case, **opts))
    del metal
    for case, change in REFINEMENTS.items():
        if case in ("source", "volume"):
            continue
        opts = ANCHOR | change
        metal = assemble(**opts)
        solutions = driven(metal, opts["around"], extra=case == "assembly")
        rows.extend(observations(metal, solutions, case=case, **opts))
        del metal
    for level in (1, 2, 3):
        opts = ANCHOR | dict(level=level, around=8)
        metal = assemble(**opts)
        rows.extend(observations(metal, driven(metal, 8), case=f"octagon{level}", **opts))
        del metal
    opts = ANCHOR | dict(around=8, order=18)
    metal = assemble(**opts)
    rows.extend(observations(metal, driven(metal, 8, extra=True), case="edge8", **opts))
    return rows, shifts


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summary(rows, shifts):
    """Sum changes in the complex differences, including the smallest displacement."""
    slopes = {
        (r["case"], r["mode"]): np.array(
            [complex(float(r[k + "_re"]), float(r[k + "_im"])) for k in ("S", "Tx", "Tz")]
        )
        for r in rows
    }

    def diff(case, mode="plate"):
        return slopes[case, mode] - slopes[case, "bare"]

    ref = diff("anchor")
    print("Plate minus bare, in ohms and ohms per metre", ref)
    errors = {}
    for case in REFINEMENTS:
        error = abs(diff(case) - ref)
        print(f"{case:12}", 100 * error / abs(ref), "%")
        errors[case] = error
    fd = {
        (float(r["h_m"]), r["mode"]): complex(float(r["Tx_re"]), float(r["Tx_im"])) for r in shifts
    }
    residuals = {h: abs(fd[h, "plate"] - fd[h, "bare"] - ref[1]) for h, _ in fd}
    for h in sorted(residuals, reverse=True):
        print(f"x ±{1000 * h:g} mm", residuals[h], "ohm/m")
    errors["displacement"] = np.array([0.0, residuals[min(residuals)], 0.0])
    spread = errors["total"] = sum(errors.values())
    print("Absolute spread", spread)
    print("Relative spread (%)", 100 * spread / abs(ref))
    print("Disabled plate exchange (%)", 100 * abs(diff("anchor", "omit") - ref) / abs(ref))

    return [dict(case=key, S=s, Tx=tx, Tz=tz) for key, (s, tx, tz) in errors.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="Directory for the result tables")
    parser.add_argument("--read", action="store_true", help="Only summarize existing tables")
    args = parser.parse_args()
    paths = [args.out / name for name in ("metal.csv", "displacements.csv")]
    if args.read:
        tables = []
        for path in paths:
            with path.open(newline="") as f:
                tables.append(list(csv.DictReader(f)))
    else:
        args.out.mkdir(parents=True, exist_ok=True)
        tables = experiment()
        for path, rows in zip(paths, tables, strict=True):
            save(path, rows)
    spreads = summary(*tables)
    if not args.read:
        save(args.out / "spread.csv", spreads)


if __name__ == "__main__":
    main()
