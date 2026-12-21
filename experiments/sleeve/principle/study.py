"""Recompute the cylindrical-mode and dielectric-edge comparisons."""

import numpy as np

from .edge import Case
from .modes import matched, trial, vacuum

K0A = 2 * np.pi * 7.1e6 * 0.001 / 299.8e6


def modes():
    eps, d = 2.3 - 0.01j, 1.5
    print("Missed dielectric loading (%), k0a =", K0A)
    print("m, |p|a, radial, transverse, 1 axial, order 2, order 4, order 8, order 16")
    for m in (0, 1, 2):
        models = [
            trial(m, d, transverse=False),
            *(trial(m, d, order=n) for n in (0, 1, 2, 4, 8, 16)),
        ]
        for x in (K0A, 0.025, 0.2, 1, 3, 10, 100):
            free = vacuum(x, m, d)
            exact = matched(x, m, d, eps)
            errors = []
            for model in models:
                projected, heat = model.response(free, x, eps)
                np.testing.assert_allclose(heat, projected.imag, rtol=2e-11)
                errors.append(100 * (projected - exact).real / (free[0, 0] - exact.real))
            print(m, f"{x:.6g}", *(f"{v:.6g}" for v in errors), sep=", ")


def edges(cuts=24):
    print("Bounds on energy. Units of metal radius a.")
    cases = [
        *(Case(h, -h) for h in (0.05, 0.5, 1, 4)),
        Case(0.5, 0),
        Case(0.5, -0.5, d=1.85 / 0.315),
    ]
    for case in cases:
        print(case, flush=True)

        def bracket(order, cap):
            lo, hi = case.bounds(cap=cap, order=order, cuts=cuts, far=64)
            print(f"  order={str(order):4}, cap={cap!s:5}, [{lo:.9f}, {hi:.9f}]", end="")
            return lo, hi

        lower, upper = bracket(None, True)
        print()
        for order, cap in ((None, False), (1, True), (1, False), (0, False)):
            lo, hi = bracket(order, cap)
            print(f"  excess (%) [{100 * (lo / upper - 1):.6f}, {100 * (hi / lower - 1):.6f}]")


if __name__ == "__main__":
    modes()
    edges()
