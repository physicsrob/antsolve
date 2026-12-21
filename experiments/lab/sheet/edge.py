"""Read the conductor charge at metal vertices approaching the circular rim."""

from dataclasses import replace
from math import pi

import numpy as np

from .solve import A, COARSE, LENGTH, TIP, solve
from .study import CENTRE, HERE, current, write


def samples(rim):
    grid = replace(COARSE, rim=rim, growth=1.6, order=14)
    result, sheet, ca, cd, plain = solve(grid, CENTRE)
    print("First panel", rim, "mm,", result["panels"], "panels", flush=True)
    # Use vertex values. Within each quadratic panel the derivative is
    # linear, and differentiating the interpolation hides the edge power.
    g = sheet.contour
    r, z = g.start.T / sheet.scale
    depth = TIP - z
    selected = (np.abs(r - A) < 1e-8) & (g.tangent[:, 1] < 0) & (depth > 0.00005) & (depth < 1.0)
    omega = 2 * pi * CENTRE * 299.8e9 / LENGTH
    for d in depth[selected]:
        values = {
            name: abs(current(sheet, coeff, d)) * 1e12 / omega
            for name, coeff in (("bare_pC", plain), ("coated_pC", cd - ca))
        }
        yield dict(first_um=1000 * rim, depth_um=1000 * d, **values)


if __name__ == "__main__":
    rows = [row for rim in (0.00002, 0.000002) for row in samples(rim)]
    write(HERE / "edge.csv", rows)
