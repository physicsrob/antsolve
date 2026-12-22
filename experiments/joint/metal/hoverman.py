"""Exercise an installed electric surface against the public Gray-Hoverman deck."""

from argparse import ArgumentParser
import csv
from math import pi
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
import torch

from antsolve.solvers.joint import fields, mesh, metal
from antsolve.solvers.joint._system import Operators
from antsolve.solvers.joint.types import Currents, ETA, Port
from ...bends import facets
from ...bends import fields as wire
from ...physics.reflector import model, study

REF = Path(model.__file__).with_name("public.csv")
RESULTS = Path(__file__).with_suffix(".csv")
ZERO = torch.zeros(3, dtype=torch.float64)
GRIDS = (8, 16, 24)


def sheet(n):
    """Use the actual SM/SC outline in the xz plane, normal toward -y."""
    flat = metal.sheet([0, 0, 0], 1.0, n)
    points = flat.points[:, [1, 0, 2]] * [0.8, 1, 1]
    return mesh.surface(points, flat.triangles)


def cross(line, k, s, z):
    """The reference study provides the separated line-to-sheet integral."""
    col = s.mapping.ravel()
    row = np.flatnonzero(col)
    inc = csr_matrix((np.sign(col[row]), (row, abs(col[row]) - 1)), shape=(col.size, s.n))
    support = facets.Mesh(s.points, s.triangles, np.zeros(s.triangles.shape), line.hz)
    return model.mutual(k, line, model.Sheet(support, inc, z), 6)


def angles():
    theta, phi, w = wire.sphere(12)
    theta = np.r_[pi / 3, theta]
    phi = np.r_[pi / 6, phi]
    t, p = np.sin(theta), np.sin(phi)
    u, q = np.cos(theta), np.cos(phi)
    n = np.column_stack((t * q, t * p, u))
    basis = np.stack((np.column_stack((u * q, u * p, -t)), np.column_stack((-p, q, 0 * p))), axis=1)
    return theta, phi, w, n, basis


def solve(base, s, direction, pol):
    """One transmission and two receiving problems sharing a factorization."""
    line, k = base.line, base.k
    sheet_z = metal.matrix(s, k)
    lhs = Operators(
        (torch.from_numpy(line.Z), torch.from_numpy(sheet_z)),
        {(1, 0): torch.from_numpy(cross(line, k, s, sheet_z).T)},
        False,
    )

    data = line.samples(k, 8)
    phase = np.exp(1j * k * (data[..., :3] @ direction))
    elements = data[..., 3:12].reshape(*phase.shape, 3, 3)
    rhs = np.einsum("ij,ijbc,pc->ibp", phase, elements, pol)
    wire_rhs = np.column_stack((line.v, line.trial.T @ rhs.reshape(-1, 2)))
    plane = [fields.incident(s, k, ZERO, direction, p) for p in pol]
    sheet_rhs = torch.stack((torch.zeros_like(plane[0]), *plane), dim=1)
    # At normal incidence every point on the sheet has phase zero.
    normal = fields.incident(s, k, ZERO, [0, 1, 0], [1, 0, 0])
    static = metal.drive(Port(s, np.broadcast_to([1.0, 0.0, 0.0], s.triangles.shape)))
    np.testing.assert_allclose(normal.numpy(), static, rtol=1e-11, atol=1e-15)

    (a, b), _, residual = lhs.solve((torch.from_numpy(wire_rhs), sheet_rhs))
    feed = line.v @ a.numpy()
    return feed, a[:, 0].numpy(), Currents(s, ZERO, b[:, 0]), residual


def trial(base, n):
    theta, phi, weight, directions, basis = angles()
    feed, a, body, residual = solve(base, sheet(n), directions[0], basis[0])
    line = wire.field(base.k, study.line_elements(base, a, 6), theta, phi)
    panel = np.einsum("ij,ipj->ip", fields.far((body,), base.k, directions).numpy(), basis)
    total = line + panel
    rx = -1j * base.k * ETA / (4 * pi) * feed[1:]
    rx_error = np.linalg.norm(total[0] - rx) / np.linalg.norm(total[0])
    omitted = np.linalg.norm(panel[0]) / np.linalg.norm(total[0])

    z = 1 / feed[0]
    accepted = 0.5 * feed[0].real
    pw, ps, rad = (wire.norm2(f[1:], weight) / (2 * ETA) for f in (line, panel, total))
    row = dict(
        cells=n,
        edges=body.surface.n,
        r_ohm=z.real,
        x_ohm=z.imag,
        accepted_w=accepted,
        air_w=rad,
        wire_w=pw,
        sheet_w=ps,
        interference_w=rad - pw - ps,
        rx_rel=rx_error,
        omit_sheet_rel=omitted,
        residual=residual,
    )
    for name, values in (("tx", total[0]), ("rx", rx)):
        for pol, value in zip(("theta", "phi"), values, strict=True):
            row[f"{name}_{pol}_re_v"] = value.real
            row[f"{name}_{pol}_im_v"] = value.imag
    return row, total[1:]


def check(rows):
    with REF.open(newline="") as f:
        ref = {
            int(r["cells"]): r
            for r in csv.DictReader(f)
            if r["subdivisions"] == "1" and r["graded"] == "1" and r["flip"] == "0"
        }
    for r in rows:
        old = ref[r["cells"]]
        if int(old["nsheet"]) != r["edges"]:
            raise ArithmeticError("check the sheet topology")
        if not np.isfinite(list(r.values())).all():
            raise ArithmeticError(r)
        for key in ("r_ohm", "x_ohm", "accepted_w", "air_w", "wire_w", "sheet_w", "interference_w"):
            np.testing.assert_allclose(r[key], float(old[key]), rtol=1e-5)
        if abs(r["air_w"] / r["accepted_w"] - 1) > 0.001 or r["residual"] > 1e-8:
            raise ArithmeticError("power discrepancy or large solve residual")
        if r["rx_rel"] > 1e-7 or r["omit_sheet_rel"] < 0.05:
            raise ArithmeticError("check the wave direction or omitted-sheet control")
        if r["accepted_w"] <= 0:
            raise ArithmeticError("nonpositive input power")
        z = complex(r["r_ohm"], r["x_ohm"])
        np.testing.assert_allclose(r["accepted_w"], 0.5 * (1 / z).real, rtol=1e-12)
        np.testing.assert_allclose(
            r["air_w"], r["wire_w"] + r["sheet_w"] + r["interference_w"], rtol=1e-12
        )
        tx, rx = (
            np.array([r[f"{a}_{p}_{x}_v"] for p in ("theta", "phi") for x in ("re", "im")])
            for a in ("tx", "rx")
        )
        np.testing.assert_allclose(
            r["rx_rel"], np.linalg.norm(tx - rx) / np.linalg.norm(tx), atol=1e-15
        )
        if len(rows) == len(GRIDS):
            for key in ("pattern_rel", "peak_rel"):
                np.testing.assert_allclose(r[key], float(old[key]), atol=1e-5)
    if len(rows) == len(GRIDS) and not rows[1]["pattern_rel"] < 0.01 < rows[0]["pattern_rel"]:
        raise ArithmeticError("unexpected change in the two-polarization pattern")


def main():
    cli = ArgumentParser(description=__doc__)
    data = cli.add_mutually_exclusive_group(required=True)
    data.add_argument("--cache", type=Path, help="compatibility cache with phase 3 inputs")
    data.add_argument(
        "--read", action="store_true", help="verify saved results without the archive"
    )
    cli.add_argument("--write", type=Path)
    cli.add_argument("--small", action="store_true", help="check only the 8 x 8 sheet")
    args = cli.parse_args()
    if args.read:
        if args.small or args.write:
            cli.error("--read uses only the saved table")
        with RESULTS.open(newline="") as f:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
        if tuple(r["cells"] for r in rows) != GRIDS:
            raise ValueError("expected three successive grids")
        check(rows)
        print("Three grids checked against the public reflector study.")
        return
    # The provider verifies the registered SHA-256 digest and preserves
    # all 301 wire segments, the original port and the first frequency.
    base = model.assemble(plate=0, cache=args.cache)
    if base.line.hz != 300e6:
        raise ValueError("unexpected first frequency")
    rows = []
    patterns = []
    for n in GRIDS[:1] if args.small else GRIDS:
        r, p = trial(base, n)
        print(
            f"{n} × {n} cells, {complex(r['r_ohm'], r['x_ohm']):.4f} Ω, "
            f"radiated/accepted {r['air_w'] / r['accepted_w']:.5%}, "
            f"reception discrepancy {r['rx_rel']:.2g}",
            flush=True,
        )
        rows.append(r)
        patterns.append(p)
    if not args.small:
        for r, p in zip(rows, patterns, strict=True):
            r.update(wire.compare_patterns(p, patterns[-1]))
            print(f"{r['cells']} cells per side, field difference {r['pattern_rel']:.3%}")
    check(rows)
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        with args.write.open("w", newline="") as f:
            w = csv.DictWriter(f, rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
