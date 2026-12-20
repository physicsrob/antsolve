"""Reproduce the boundary experiment from the repository root."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import linalg

from .body import ETA, cube, sphere
from .reference import DIPOLE, mie, plane, point_source, source_slope, sphere_rule

CENTER = np.zeros(3)
SIDE = 0.08
K = 6.283185308 * 299792458 / 299.8e6
POSITION = np.array([0.0, 0.0, 0.2])
DIRECTIONS = np.array([[0, 0, 1], [1, 0, 0]])
LOSSY = 2 - 0.2j


def parts(name, value):
    return {name + "_re": value.real, name + "_im": value.imag}


def illumination(body, rhs, q, order=8):
    """Integrate scattered power and test extinction by the incident field."""
    directions, weights = sphere_rule(order)
    far = body.far(q, directions)
    psca = weights @ np.sum(abs(far) ** 2, axis=1) / (2 * ETA)
    pext = 0.5 * np.vdot(rhs, q).real
    f, b = body.far(q, [[0, 0, 1], [0, 0, -1]])[:, 0]
    return psca, pext, f, b


def incoming_flux(body, q, incident, radius, order):
    """Inward real power on a sphere enclosing the body, excluding all sources."""
    directions, weights = sphere_rule(order)
    points = radius * directions
    e, h = body.potentials(q, points)
    ei, hi = incident(body.k, points)
    # The incident field alone has zero net flux. Integrate the other three terms.
    flux = np.cross(e, (h + hi).conj()) + np.cross(ei, h.conj())
    return -0.5 * radius**2 * (weights @ np.sum(directions * flux.real, axis=1))


def volume(body, q, eps, order):
    """Independently integrate interior loss and radiate polarization current."""
    u, w = np.polynomial.legendre.leggauss(order)
    points = np.stack(np.meshgrid(*([SIDE * u / 2] * 3)), axis=-1).reshape(-1, 3)
    weights = np.prod(np.meshgrid(*([SIDE * w / 2] * 3)), axis=0).ravel()
    e, _ = body.potentials(q, points, interior=eps)
    loss = -0.5 * body.k * eps.imag / ETA * (weights @ np.sum(abs(e) ** 2, axis=1))
    f = (weights * np.exp(1j * body.k * points[:, 2])) @ e[:, 0]
    return loss, body.k**2 * (eps - 1) / (4 * np.pi) * f


def nearby(body, q, n, rings):
    """Two external samples, at the wire-like clearance and much closer."""
    gaps = np.array([0.034, 0.001])
    points = np.zeros((len(gaps), 3))
    points[:, 0] = SIDE / 2 + gaps
    e, _ = body.potentials(q, points)
    alternate, _ = body.potentials(q, points, cutoff=7)
    dyad, _ = body.fields(q, points)
    for p, gap in enumerate(gaps):
        yield dict(
            n=n,
            rings=rings,
            unknowns=2 * body.n,
            cell_mm=1000 * SIDE / n / 2**rings,
            gap_mm=1000 * gap,
            **parts("Ex", e[p, 0]),
            **parts("Ey", e[p, 1]),
            **parts("Ez", e[p, 2]),
            delta_cutoff=np.linalg.norm(e[p] - alternate[p]),
            delta_dyad=np.linalg.norm(e[p] - dyad[p]),
        )


def cubes():
    scattering, proximity = [], []
    for n in (2, 4, 6, 8):
        body = cube(CENTER, SIDE, n, K)
        rhs = body.test(*plane(K, body.points))
        for eps in (1, 2, LOSSY):
            q = body.solve(eps, rhs)
            psca, pext, f, b = illumination(body, rhs, q)
            flux = incoming_flux(body, q, plane, 0.16, 9)
            losses = {}
            if eps == LOSSY:
                for order in (8, 10):
                    loss, fv = volume(body, q, eps, order)
                    losses[f"volume_{order}_W"] = loss
                    losses[f"Fvol_{order}_rel_error"] = abs(fv / f - 1)
                proximity.extend(nearby(body, q, n, 0))
            scattering.append(
                dict(
                    n=n,
                    unknowns=2 * body.n,
                    **parts("eps", eps),
                    Psca_W=psca,
                    Pext_W=pext,
                    Pext_minus_Psca_W=pext - psca,
                    Pin_W=flux,
                    **parts("Ffwd_V", f),
                    **parts("Fback_V", b),
                    **losses,
                )
            )
        for rings in {4: (2, 4, 6), 6: (2, 4, 5), 8: (5,)}.get(n, ()):
            body = cube(CENTER, SIDE, n, K, rings=rings)
            rhs = body.test(*plane(K, body.points))
            proximity.extend(nearby(body, body.solve(LOSSY, rhs), n, rings))
    return scattering, proximity


def source_rhs(body, source=point_source, position=POSITION):
    return np.stack(
        [body.test(*source(body.k, body.points, position, axis)) for axis in DIRECTIONS], axis=1
    )


def dipole_results(body, eps, level):
    """Self impedance and its two derivatives, both source and receiver move."""
    b = source_rhs(body)
    db = source_rhs(body, source_slope)
    q = body.solve(eps, b)
    z = np.diag(body.reaction(b, q))
    dz = np.diag(body.reaction(db, q) + body.reaction(b, body.solve(eps, db)))
    de = np.diag(body.reaction(b, body.derivative(eps, b)))
    u, w = sphere_rule(10)
    prefactor = -1j * body.k * ETA / (4 * np.pi)
    for i, axis in enumerate(DIRECTIONS):
        far = body.far(q[:, i], u)
        inc = prefactor * np.exp(1j * body.k * (u @ POSITION))[:, None]
        far += inc * (axis - u * (u @ axis)[:, None])
        prad = w @ np.sum(abs(far) ** 2, axis=1) / (2 * ETA)
        pin = body.k**2 * ETA / (12 * np.pi) + 0.5 * z[i].real
        es, _ = body.potentials(q[:, i], [POSITION])
        z0, dz0, de0 = DIPOLE[eps][:, i]
        yield dict(
            level=level,
            **parts("eps", eps),
            direction=("radial", "tangential")[i],
            **parts("Z", z[i]),
            abs_err_Z=abs(z[i] - z0),
            **parts("dZ_dd", dz[i]),
            abs_err_dZ_dd=abs(dz[i] - dz0),
            **parts("dZ_de", de[i]),
            abs_err_dZ_de=abs(de[i] - de0),
            abs_err_potential=abs(z[i] + es[0] @ axis),
            Prad_W=prad,
            Pin_minus_Prad_W=pin - prad,
        )


def spheres():
    planes, near = [], []
    radius, k = 0.1, 10.0
    area = np.pi * radius**2
    for level in (2, 3, 4, 5):
        for matched in (False, True):
            body = sphere(CENTER, radius, level, k, match_volume=matched)
            rhs = body.test(*plane(k, body.points))
            for eps in DIPOLE if matched else (2,):
                q = body.solve(eps, rhs)
                psca, pext, f, b = illumination(body, rhs, q)
                qsca = psca * 2 * ETA / area
                qabs = (pext - psca) * 2 * ETA / area
                q0, ext0, f0, b0 = mie(k * radius, eps)
                planes.append(
                    dict(
                        level=level,
                        volume_matched=int(matched),
                        unknowns=2 * body.n,
                        volume_ratio=body.volume / (4 * np.pi * radius**3 / 3),
                        **parts("eps", eps),
                        Qsca=qsca,
                        abs_err_Qsca=abs(qsca - q0),
                        Qabs=qabs,
                        abs_err_Qabs=abs(qabs - (ext0 - q0)),
                        **parts("Ffwd_V", f),
                        abs_err_Ffwd_V=abs(f - f0 * radius),
                        **parts("Fback_V", b),
                        abs_err_Fback_V=abs(b - b0 * radius),
                    )
                )
                if matched:
                    near.extend(dipole_results(body, eps, level))
    return planes, near


def corners():
    """A probe just outside the +x face, one mm in from the other two faces."""
    xyz = [[0.041, 0.039, 0.039]]
    cases = [
        (4, 1, 0, 10),
        (4, 1, 5, 10),
        (4, 4, 5, 10),
        (4, 4, 6, 10),
        (4, 4, 6, 14),
        (6, 3, 6, 10),
    ]
    for n, width, level, order in cases:
        body = cube(CENTER, SIDE, n, K, corner=level, width=width, order=order)
        rhs = body.test(*plane(K, body.points))
        matrix = body.matrix(LOSSY)
        norm_inf = np.linalg.norm(matrix, np.inf)
        lu, piv = linalg.lu_factor(matrix.T, overwrite_a=True)
        rcond, info = linalg.lapack.zgecon(lu, norm_inf)
        if info:
            raise RuntimeError("condition estimate failed")
        q = linalg.lu_solve((lu, piv), rhs, trans=1)
        e, _ = body.potentials(q, xyz)
        alternate, _ = body.potentials(q, xyz, cutoff=7)
        yield dict(
            n=n,
            width=width,
            levels=level,
            order=order,
            unknowns=2 * body.n,
            min_mm=1000 * SIDE / n / 2**level,
            cond_inf_est=1 / rcond,
            **parts("Ex", e[0, 0]),
            **parts("Ey", e[0, 1]),
            **parts("Ez", e[0, 2]),
            delta_cutoff=np.linalg.norm(e - alternate),
        )


def conditioning():
    """Assemble both orders independently before testing signed reciprocity."""
    for rings in (0, 4):
        for order in (8, 10, 14):
            body = cube(CENTER, SIDE, 4, K, order=order, both=True, rings=rings)
            matrix = body.matrix(LOSSY)
            rhs = body.test(*plane(K, body.points))
            lu, piv = linalg.lu_factor(matrix)
            q = linalg.lu_solve((lu, piv), rhs)
            rcond, info = linalg.lapack.zgecon(lu, np.linalg.norm(matrix, 1))
            if info:
                raise RuntimeError("condition estimate failed")
            pext = 0.5 * np.vdot(rhs, q).real
            residual = np.linalg.norm(matrix @ q - rhs) / np.linalg.norm(rhs)
            matrix[body.n :] *= -1
            curl = matrix[: body.n, body.n :]
            yield dict(
                rings=rings,
                order=order,
                unknowns=2 * body.n,
                cond1_est=1 / rcond,
                residual=residual,
                Pext_W=pext,
                signed_skew=np.linalg.norm(matrix - matrix.T) / np.linalg.norm(matrix),
                curl_skew=np.linalg.norm(curl - curl.T) / np.linalg.norm(curl),
            )


def write(folder, name, rows):
    columns = dict.fromkeys(key for row in rows for key in row)
    with (folder / name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: format(v, ".12g") if isinstance(v, float) else v for k, v in row.items()}
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write CSVs in this folder")
    parser.add_argument(
        "--case", choices=("cube", "sphere", "corner", "conditioning", "all"), default="all"
    )
    args = parser.parse_args()
    tables = {}
    if args.case in ("sphere", "all"):
        tables["sphere.csv"], tables["dipole.csv"] = spheres()
    if args.case in ("cube", "all"):
        tables["cube.csv"], tables["proximity.csv"] = cubes()
    if args.case in ("corner", "all"):
        tables["corner.csv"] = list(corners())
    if args.case in ("conditioning", "all"):
        tables["conditioning.csv"] = list(conditioning())
    for name, rows in tables.items():
        if args.output:
            args.output.mkdir(parents=True, exist_ok=True)
            write(args.output, name, rows)
        print(
            name,
            len(rows),
            "rows. Last row",
            ", ".join(
                f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}" for k, v in rows[-1].items()
            ),
        )


if __name__ == "__main__":
    main()
