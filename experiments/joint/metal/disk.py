"""Compare the full open-conductor matrix with the normal-incidence disk series."""

from argparse import ArgumentParser
import csv
from math import pi
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

from antsolve.solvers.joint import mesh, metal
from antsolve.solvers.joint.types import ETA, Port
from ...physics.disk.reference import series

GRIDS = ((24, 5), (48, 9), (80, 15))
K = 1.0
RADIUS = 0.6
STEP = 1e-4 * RADIUS
RESULTS = Path(__file__).with_name("disk.csv")


def disk(sides, rings):
    """Inscribed unit disk with progressively smaller radial steps near the rim."""
    points = [(0.0, 0.0, 0.0)]
    for i in range(1, rings + 1):
        radius = np.sin(pi * i / (2 * rings))
        count = 4 * round(sides * radius / 4)
        phi = (np.arange(count) + 0.5 * (i % 2)) * (2 * pi / count)
        points.extend(zip(radius * np.cos(phi), radius * np.sin(phi), np.zeros(count), strict=True))
    p = np.array(points)
    return p, Delaunay(p[:, :2]).simplices.copy()


def radiation(surface, coefficients):
    """Integrate both outgoing polarizations without wave or matrix code from the package."""
    # Unit total quadrature weight on each triangle. Area cancels in J dS.
    x, w = np.polynomial.legendre.leggauss(4)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    weight = (np.outer(w, w) * (1 - u) / 2).reshape(-1)
    bary = np.stack((u, (1 - u) * v, (1 - u) * (1 - v)), axis=2).reshape(-1, 3)
    tri = surface.xyz
    positions = bary @ tri
    labels = surface.mapping
    outward = np.r_[0j, coefficients][np.abs(labels)] * np.sign(labels)
    j = np.einsum("iqaj,ia->iqj", positions[:, :, None, :] - tri[:, None], outward)
    moments = (j * (weight / 2)[None, :, None]).reshape(-1, 3)
    points = positions.reshape(-1, 3)
    # Integrate over the full sphere, using the transverse Cartesian projection.
    mu, w = np.polynomial.legendre.leggauss(8)
    phi = np.arange(16) * pi / 8
    total = 0.0
    for z, wt in zip(mu, w, strict=True):
        r = np.sqrt(1 - z * z)
        n = np.stack((r * np.cos(phi), r * np.sin(phi), np.full_like(phi, z)), axis=1)
        current = np.exp(1j * K * (n @ points.T)) @ moments
        transverse = current - n * (current * n).sum(axis=1, keepdims=True)
        total += wt * (pi / 8) * np.sum(abs(transverse) ** 2)
    return total * (K * ETA / (4 * pi)) ** 2 / (2 * ETA)


def coefficient(points, triangles, radius):
    s = mesh.surface(points * radius, triangles)
    # A 1 V/m x-polarized incident field has constant phase over z = 0.
    b = metal.drive(Port(s, np.broadcast_to([1.0, 0.0, 0.0], triangles.shape)))
    z = metal.matrix(s, K)
    current = np.linalg.solve(z, b)
    work = 0.5 * (b @ current).real
    outgoing = radiation(s, current)
    incident = pi * radius**2 / (2 * ETA)
    return s.n, outgoing / incident, outgoing / work - 1


def measure(sides, rings):
    p, tri = disk(sides, rings)
    # Keep connectivity fixed for the centered difference. Average the
    # same two values to estimate the scattering at the midpoint.
    _, q0, e0 = coefficient(p, tri, RADIUS - STEP)
    edges, q1, e1 = coefficient(p, tri, RADIUS + STEP)
    exact, dq = series(K * RADIUS)
    q = 0.5 * (q1 + q0)
    slope = (q1 - q0) / (2 * STEP)
    return dict(
        sides=sides,
        rings=rings,
        edges=edges,
        q_lower=q0,
        q_upper=q1,
        q=q,
        dq_da=slope,
        q_rel=q / exact - 1,
        slope_rel=slope / (K * dq) - 1,
        power_rel=max(abs(e0), abs(e1)),
    )


def verify(rows):
    exact, dq = series(K * RADIUS)
    if [(r["sides"], r["rings"]) for r in rows] != list(GRIDS):
        raise ValueError("expected three successive grids")
    for r in rows:
        q0, q1 = r["q_lower"], r["q_upper"]
        np.testing.assert_allclose(
            [
                0.5 * (q1 + q0),
                (q1 - q0) / (2 * STEP),
                r["q"] / exact - 1,
                r["dq_da"] / (K * dq) - 1,
            ],
            [r["q"], r["dq_da"], r["q_rel"], r["slope_rel"]],
            rtol=1e-10,
        )
        if not 0 <= r["power_rel"] < 1e-7:
            raise ArithmeticError("check scattered power against extinction")
    for metric, limit in (("q_rel", 0.01), ("slope_rel", 0.02)):
        a, b, c = [abs(r[metric]) for r in rows]
        if not (c < b < a and c < limit):
            raise ArithmeticError(f"check {metric} convergence, {a}, {b}, {c}")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", type=Path, help="Write the results to this file")
    cli.add_argument("--grid", type=int, choices=range(len(GRIDS)), help="Run one grid only")
    cli.add_argument(
        "--read", action="store_true", help="Check the committed evidence without solving"
    )
    args = cli.parse_args()
    if args.read:
        if args.write or args.grid is not None:
            cli.error("--read uses only the saved table")
        with RESULTS.open(newline="") as f:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    else:
        chosen = GRIDS if args.grid is None else [GRIDS[args.grid]]
        rows = [measure(n, m) for n, m in chosen]
    for r in rows:
        print(
            f"{r['edges']:.0f} currents, Q error {r['q_rel']:+.4%}, "
            f"slope error {r['slope_rel']:+.4%}, largest relative power discrepancy {r['power_rel']:.2g}"
        )
    if args.grid is None:
        verify(rows)
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        with args.write.open("w", newline="") as f:
            writer = csv.DictWriter(f, rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
