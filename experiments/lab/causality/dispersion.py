"""A conditional finite-band dispersion test. Positive tails are left unknown."""

import numpy as np
from scipy.interpolate import PchipInterpolator

from .circuit import PLOTS, markers, response, simulation


def cauchy(knots, values, z, method):
    """Principal value of the piecewise polynomial divided by t-z.

    Divide each cubic by t-z exactly. Combine logs at every shared knot
    before evaluating so that the two sides cancel even at z = knot.
    """
    h = np.diff(knots)
    if method == "pchip":
        a, b, c, d = PchipInterpolator(knots, values).c
    else:
        assert method == "linear"
        a = b = 0.0
        c, d = np.diff(values) / h, values[:-1]
    v = np.atleast_1d(z)[:, None] - knots
    assert np.all(v[:, 0] != 0) and np.all(v[:, -1] != 0)
    t = v[:, :-1]
    integral = h * (c + b * (t + h / 2) + a * (t * t + t * h / 2 + h * h / 3))
    remainder = d + t * (c + t * (b + t * a))
    logs = np.log(np.where(v == 0, 1, abs(v)))
    jumps = remainder[:, :-1] - remainder[:, 1:]
    interior = (jumps * logs[:, 1:-1]).sum(axis=1)
    ends = remainder[:, -1] * logs[:, -1] - remainder[:, 0] * logs[:, 0]
    return integral.sum(axis=1) + interior + ends


def inside(xg, g, x, method):
    """The known-band part of B with the same units as G."""
    assert np.all(xg[0] < x) and np.all(x < xg[-1])
    return (cauchy(xg, g, x, method) - cauchy(xg, g, -x, method)) / np.pi


def discrepancy(x, residual):
    """Smallest uniform vertical correction to B for monotone residual / x."""
    assert np.all(np.diff(x) > 0)
    off = residual / x
    mismatch = (off[:, None] - off[None, :]) / (1 / x[:, None] + 1 / x[None, :])
    return np.triu(mismatch).max()


def comparison(rows, method, source, dense):
    xg = rows.x[~rows.imag]
    use = rows.imag & (rows.x >= 0.37) & (rows.x <= 0.49)
    x = rows.x[use]
    if source == "graph":
        assert not dense
        g, b = rows.y[~rows.imag], rows.y[use]
    else:
        if dense:
            xg = np.linspace(xg[0], xg[-1], 321)
        if source == "exact":

            def fn(t):
                return response("Chu+C", t, (0.43, 16, 7, 0.2))
        else:
            assert source == "sheet"
            fn = simulation
        g, b = fn(xg).real, fn(x).imag
    return discrepancy(x, b - inside(xg, g, x, method))


def main():
    print("Min vertical correction to B for monotonicity, mS")
    print("Plot interpolation graph sheet-sparse sheet-dense exact-sparse exact-dense")
    for plot in PLOTS:
        rows = markers(plot)
        for method in ("linear", "pchip"):
            scores = [comparison(rows, method, "graph", False)]
            for case in ("sheet", "exact"):
                scores.extend(comparison(rows, method, case, dense) for dense in (False, True))
            print(plot, method, *(f"{v:.6f}" for v in scores))


if __name__ == "__main__":
    main()
