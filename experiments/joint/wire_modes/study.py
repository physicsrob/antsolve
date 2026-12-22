"""Opposite and equal drives on parallel tubes separated by 1.1 diameters."""

from argparse import ArgumentParser
import csv
from dataclasses import replace
import sys

import numpy as np
from scipy import linalg, sparse

from antsolve.solvers.joint import coupling, metal, modes, tube
from antsolve.solvers.joint.types import K_PER_HZ
from ...physics.coupled import pair


CASE = pair.Pair(spacing=1.1, length=0.040, radius=0.001, hz=1.8e9)
SPAN = 0.004


def row(method, level, around, sign, order, size, y, dy, **kwargs):
    return dict(
        method=method,
        level=level,
        around=around,
        drive="opposite" if sign < 0 else "equal",
        order=order,
        unknowns=size,
        Y_real=y.real,
        Y_imag=y.imag,
        dY_real=dy.real,
        dY_imag=dy.imag,
        **kwargs,
    )


def circular():
    """Separate circular-tube calculation with global axial and angular bases."""
    for sign in (-1, 1):
        terms = pair.moments(CASE, 64, 14, sign)
        derivative = pair.moments(CASE, 64, 14, sign, derivative=True)
        for n, m in ((40, 14), (64, 10), (64, 14)):
            (s,) = pair.solve(terms, [SPAN], axial=n, angular=m, derivative=derivative)
            yield row("circular", n, "", sign, m, n * (1 + 2 * m), s.y, s.derivative)


def solution(a, b, p):
    if p is None:
        return linalg.solve(a, b, assume_a="sym")
    return p @ linalg.solve((p.T @ a) @ p, p.T @ b, assume_a="sym")


def mid_arm(surface, x, n):
    # The upper arm is graded symmetrically. At its middle, read the
    # edge crossing current from each sector at equal axial coordinate.
    center = (CASE.length + SPAN) / 4
    xyz = surface.xyz
    sel = np.isclose(xyz[..., 2], center, rtol=0, atol=1e-12)
    rows, columns = np.nonzero(~sel & (sel.sum(axis=1) == 2)[:, None] & (xyz[..., 2] < center))
    assert len(rows) == n
    labels = surface.mapping[rows, columns]
    return np.sign(labels) * x[abs(labels) - 1]


def faceted(n, level, order, mutual):
    """Solve both symmetries at fixed vertices, triangles, axial cuts and drive."""
    h = CASE.length / 2
    port = tube.dipole((0, 0, -h), (0, 0, h), CASE.radius, SPAN, around=n, level=level)
    left = port.surface
    right = replace(left, points=left.points * [-1, -1, 1])
    k = K_PER_HZ * CASE.hz
    a = metal.matrix(left, k, order=order)
    b = metal.drive(port)
    offset = np.array([2 * CASE.radius * CASE.spacing, 0.0, 0.0])
    c = coupling.mutual(right, left, k, offset, order=mutual)
    dc = coupling.mutual(right, left, k, offset, order=mutual, derivative=True)[0].copy()
    dc *= 2 * CASE.radius

    # A half-turn about the common midpoint interchanges conductors.
    # The expected block symmetry is an independent quadrature check.
    # Retain the computed blocks as-is, including any asymmetry.
    def symmetry(block):
        return linalg.norm(block - block.T) / linalg.norm(block)

    err, derr = symmetry(c), symmetry(dc)
    print(
        f"{n} sides, mutual skew {err:.3g}, derivative skew {derr:.3g}", file=sys.stderr, flush=True
    )
    full = np.block([[a, c.T], [c, a]])
    drives = np.column_stack((np.r_[b, -b], np.r_[b, b]))
    count = left.n
    reference = solution(full, drives, None)
    for m in sorted({0, 1, 2, 3, n // 2}):
        if m > n // 2:
            continue
        lift = modes.projection(left, n, m).numpy()
        if m == n // 2:
            np.testing.assert_array_equal(lift, np.eye(count))
            x = reference
        else:
            p = sparse.block_diag((lift, lift), format="csr")
            x = solution(full, drives, p)
        for i, sign in enumerate((-1, 1)):
            wire, other = x[:count, i], x[count:, i]
            flow = mid_arm(left, reference[:count, i], n)
            y = (drives[:, i] @ x[:, i]) / 2
            dy = -(other @ dc @ wire)
            ring = mid_arm(left, wire, n)
            facing = abs((ring[-1] + ring[0]) / (2 * ring.mean()))
            yield row(
                "faceted",
                level,
                n,
                sign,
                m,
                2 * lift.shape[1],
                y,
                dy,
                quadrature=order,
                mutual=mutual,
                facing=facing,
                ring_rms=linalg.norm(ring - flow) / linalg.norm(flow),
                skew=err,
                derivative_skew=derr,
            )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--sides", type=int, nargs="+", default=[8, 12])
    cli.add_argument("--level", type=int, default=1)
    cli.add_argument("--order", type=int, default=12)
    cli.add_argument("--mutual", type=int, default=6)
    cli.add_argument("--reference", action="store_true")
    args = cli.parse_args()
    fieldnames = "method level around drive order unknowns Y_real Y_imag dY_real dY_imag quadrature mutual facing ring_rms".split()
    if not args.reference:
        fieldnames += ["skew", "derivative_skew"]
    output = csv.DictWriter(sys.stdout, fieldnames, lineterminator="\n")
    output.writeheader()
    if args.reference:
        output.writerows(circular())
    else:
        for n in args.sides:
            output.writerows(faceted(n, args.level, args.order, args.mutual))
            sys.stdout.flush()
