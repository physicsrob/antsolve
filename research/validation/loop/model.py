"""Exploratory image-loop reconstruction, independent of the scanned observations."""

from functools import lru_cache

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, box, surface

INCH = 0.0254
PERIMETER = 12.09 * INCH
RADIUS = 0.016 * INCH
SPAN = INCH / 8
SIZE = np.array((2.36, 1.02, 2.60)) * INCH
EPSILON = {"empty": None, "ptfe": 2.1, "high": 10.0}


@lru_cache(maxsize=12)
def square(metal, span=SPAN, width=4 * RADIUS):
    """Unbroken flat PEC strip in xz. Drive up the center of the right side."""
    half = PERIMETER / 8
    outer = half + width / 2
    inner = half - width / 2
    grid = np.concatenate(
        (
            np.linspace(-outer, -inner, metal, endpoint=False),
            np.linspace(-inner, -span / 2, 9 * metal, endpoint=False),
            np.linspace(-span / 2, span / 2, metal, endpoint=False),
            np.linspace(span / 2, inner, 9 * metal, endpoint=False),
            np.linspace(inner, outer, metal + 1),
        )
    )
    n = len(grid) - 1
    indices, faces, field = {}, [], []
    for i in range(n):
        for j in range(n):
            if min(i, j, n - 1 - i, n - 1 - j) >= metal:
                continue
            a, b, c, d = [
                indices.setdefault(pt, len(indices))
                for pt in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
            ]
            faces.extend(
                ((a, b, c), (a, c, d)) if (i + j) % 2 else ((a, b, d), (b, c, d))
            )
            on = i >= n - metal and 10 * metal <= j < 11 * metal
            field.extend([(0.0, 0.0, 1 / span if on else 0.0)] * 2)
    points = [(grid[i], 0.0, grid[j]) for i, j in indices]
    return Port(surface(points, faces), np.array(field))


@lru_cache(maxsize=6)
def block(level):
    return box((0, 0, 0), SIZE, (2 * level, level, 2 * level))


@torch.no_grad()
def admittance(x, name, metal=1, level=2, span=SPAN, width=4 * RADIUS, order=12):
    """x = physical perimeter / free space wavelength. Return millisiemens."""
    eps = EPSILON[name]
    system = DefaultSolver().prepare_surfaces(
        square(metal, span, width),
        frequency_hz=x * 299792458 / PERIMETER,
        order=order,
        mutual_order=8,
        solid=None if eps is None else block(level),
    )
    solution = system.solve(epsilon_r=eps)
    return 1000 * complex(solution.current)
