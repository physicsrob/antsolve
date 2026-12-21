"""Follow-up with constant sheet potential around each wire cross section."""

import numpy as np
from numpy.polynomial import Chebyshev

from .study import EPS, GRIDS, save
from .torus import Meridian


def evaluate(radius, m, grid):
    problem = Meridian.build(radius, m, *grid)
    air = problem.solve(1.0, relaxed=True)
    coat = problem.solve(EPS, relaxed=True)
    row = dict(
        R=radius,
        m=m,
        air_relaxed=air["g"],
        coated_relaxed=coat["g"],
        loading_relaxed=air["g"] - coat["g"],
        air_charge=air["density"][1],
        coated_charge=coat["density"][1],
    )
    for name, result in (("air", air), ("coated", coat)):
        # cos(i theta)=T_i(cos(theta)). Find extrema across the whole circle.
        profile = Chebyshev(result["density"])
        roots = profile.deriv().roots()
        stationary = roots.real[(abs(roots.imag) < 1e-10) & (abs(roots.real) < 1)]
        density = profile(np.r_[-1.0, 1.0, stationary])
        row.update(
            {
                name + "_inner": density[0],
                name + "_outer": density[1],
                name + "_min": min(density),
                name + "_max": max(density),
                name + "_conservation": result["conservation"],
                name + "_jump": max(result["jump_a"], result["jump_b"]),
            }
        )
    return row


def main():
    rows = []
    for m in (1, 0):
        for radius in (4, 8, 16, 32):
            fine = evaluate(radius, m, GRIDS["reference"])
            small = evaluate(radius, m, (10, 10, 64))
            fine["change"] = max(
                abs(small[k] - v)
                for k, v in fine.items()
                if not k.endswith(("_jump", "_conservation"))
            )
            rows.append(fine)
    save("relaxed", rows)


if __name__ == "__main__":
    main()
