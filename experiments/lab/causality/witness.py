"""Exploratory construction of positive-real responses crossing every graph box."""

from argparse import ArgumentParser
import json
from pathlib import Path
from warnings import catch_warnings, filterwarnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning

from ..delta.curves import read
from .axis import combined, part
from .circuit import K, PLOTS, Markers, markers, response
from .study import HERE

POLES = np.arange(40, 181) / 200
Q = 12.0


def admittances(x, q, poles):
    """Unit-peak series RLC admittances plus a 1 pF capacitor. Return slopes in x too."""
    ratio = x[:, None] / poles
    y = 1 / (1 + 1j * q * (ratio - 1 / ratio))
    slope = -1j * q * (1 / poles + poles / x[:, None] ** 2) * y**2
    return np.column_stack((y, 1j * K * x)), np.column_stack((slope, np.full(len(x), 1j * K)))


def shape(peak, q, wide, poles):
    """Impose slope signs away from turnarounds and slope changes near them."""
    grid = np.linspace(0.10, 0.75, 651) if wide else np.linspace(0.24, 0.59, 351)
    _, slope = admittances(grid, q, poles)
    low, high = peak - 0.030, peak + 0.030
    g = slope.real * np.sign(grid - peak)[:, None]
    b = -slope.imag * np.sign((grid - low) * (grid - high))[:, None]
    delta = np.diff(slope, axis=0)
    # At the extreme wings only constrain the signs. The derivative
    # of each series-resonator conductance vanishes at DC.
    scale = np.where((grid < 0.24) | (grid > 0.59), 500.0, 1.0)
    g *= scale[:, None]
    b *= scale[:, None]
    mid = (grid[1:] + grid[:-1]) / 2
    return np.vstack(
        (
            g[abs(grid - peak) > 0.004],
            b[(abs(grid - low) > 0.006) & (abs(grid - high) > 0.006)],
            delta[abs(mid - peak) < 0.005].real,
            delta[abs(mid - low) < 0.007].imag,
            -delta[abs(mid - high) < 0.007].imag,
        )
    )


def witness(rows, full, q=Q, wide=False, poles=POLES):
    params = [float(full[k]) for k in ("p", "g_mS", "Q", "C_pF")]
    x = rows.x + rows.dx * np.array([[-1], [0], [1]])
    y = rows.pick(response("Chu+C", x, params))

    def at(indices):
        # Select two horizontal locations in each graph box. Bracketing
        # its vertical interval suffices by continuity, even at a turn.
        test = x[indices, np.arange(len(rows.x))]
        matrix, _ = admittances(test, q, poles)
        return rows.pick(matrix.T).T

    slopes = shape(float(full["x_peak"]), q, wide, poles)
    a = np.vstack((at(y.argmin(axis=0)), -at(y.argmax(axis=0)), slopes))
    budget = np.r_[-rows.dy, -rows.dy, np.zeros(len(slopes))]
    rhs = np.r_[rows.y, -rows.y, np.full(len(slopes), -0.5)]
    with catch_warnings():
        # SciPy passes threads through to HiGHS.
        filterwarnings(
            "ignore", message="Unrecognized options.*threads.*", category=OptimizeWarning
        )
        fit = linprog(
            np.r_[0.02 * poles, 0.02, 1.0],
            np.column_stack((a, budget)),
            rhs,
            bounds=[(0, 30)] * len(poles) + [(0, 2), (0, None)],
            options={"threads": 1},
        )
    if not fit.success:
        raise ArithmeticError(fit.message)
    return dict(
        Q=q,
        C_pF=fit.x[-2],
        fractional_dy=fit.x[-1],
        modes=[[p, g] for p, g in zip(poles, fit.x[:-2], strict=True) if g > 1e-11],
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--combined", action="store_true")
    options.add_argument("--tails", action="store_true")
    options.add_argument("--extension", action="store_true")
    parser.add_argument("--paper", type=Path, default=HERE.parent / "paper" / "peters_richmond.csv")
    args = parser.parse_args()
    fits = {r["plot"]: r for r in read(HERE / "fits.csv") if r["model"] == "Chu+C"}
    if args.tails:
        rows = combined(1.015, paper=args.paper)
        points = Markers(*(np.array(col) for col in zip(*rows, strict=True)))
        poles = np.r_[0.05, POLES, 1.5]
        results = {str(q): witness(points, fits["burke"], q, True, poles) for q in (12, 16, 20)}
        out = "tails.json"
    elif args.extension:
        rows = combined(1.015, paper=args.paper)
        points = Markers(*(np.array(col) for col in zip(*rows, strict=True)))
        results = {
            f"q{q}_{label}": witness(points, fits["burke"], q, wide)
            for q in (16, 20)
            for label, wide in (("central", False), ("wide", True))
        }
        out = "extension.json"
    elif args.combined:
        datasets = {str(factor): combined(factor) for factor in (1.010, 1.015, 1.018)}
        datasets["peters"] = [
            (c == "B", *row) for c in "GB" for row in part("peters", c, paper=args.paper)
        ]
        datasets["four"] = combined(1.015, paper=args.paper)
        results = {}
        for name, rows in datasets.items():
            points = Markers(*(np.array(col) for col in zip(*rows, strict=True)))
            results[name] = witness(points, fits["burke"])
        out = "combined.json"
    else:
        results = {name: witness(markers(name), fits[name]) for name in PLOTS}
        out = "witnesses.json"
    for key, w in results.items():
        print(key, len(w["modes"]), w["C_pF"], w["fractional_dy"])
    if args.write:
        (HERE / out).write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
