"""Signed angular current coefficients on the nominal doublet, in a facing frame."""

import csv
from math import acosh, atan2, exp
import sys

import numpy as np

from . import fields, geometry

HEIGHTS = (1.01, 4.0, 8.0, 12.0, 14.98)


def reference(radius, spacing):
    """Normalized cosines of order 1 and 2 on an infinite differential TEM pair."""
    q = exp(-acosh(spacing / (2 * radius)))
    return 2 * q, 2 * q**2


def sample(sol, z, side):
    """Current along +z in A, normalized cosines and sines with angle zero facing the other line."""
    t = sol.tube
    line = (
        (t.tangent[:, 2] == side) & (side * t.origin[:, 1] > 0) & np.all(t.curvature == 0, axis=1)
    )
    u = side * (z - t.origin[:, 2]) / t.length
    i = np.flatnonzero(line & (u >= -1.0e-10) & (u <= 1 + 1.0e-10))[0]
    coeff = fields._sample(sol, i, u[i].clip(0, 1))
    inward = atan2(-side * t.e2[i, 1], -side * t.e1[i, 1])
    angle = inward * np.arange(1, len(coeff) // 2 + 1)
    c, s = np.cos(angle), np.sin(angle)
    x, y = coeff[1::2], coeff[2::2]
    return side * coeff[0], (x * c + y * s) / coeff[0], (y * c - x * s) / coeff[0]


def rows(level):
    from .surface import integrate, solve

    spacing = 0.05
    tube = geometry.doublet(level, spacing=spacing)
    sol = solve(integrate(tube, m=2, threads=2))
    c1, c2 = reference(tube.a, spacing)
    for z in HEIGHTS:
        for side in (-1, 1):
            current, c, s = sample(sol, z, side)
            out = dict(
                level=level,
                z_m=z,
                y_mm=500 * spacing * side,
                tem_c1=c1,
                tem_c2=c2,
                iz_real_a=current.real,
                iz_imag_a=current.imag,
            )
            for prefix, values in (("c", c), ("s", s)):
                for j, v in enumerate(values, start=1):
                    out[f"{prefix}{j}_real"] = v.real
                    out[f"{prefix}{j}_imag"] = v.imag
            yield out


if __name__ == "__main__":
    data = [r for level in (1, 2, 3) for r in rows(level)]
    writer = csv.DictWriter(sys.stdout, fieldnames=tuple(data[0]), lineterminator="\n")
    writer.writeheader()
    for record in data:
        writer.writerow({k: format(v, ".14g") for k, v in record.items()})
