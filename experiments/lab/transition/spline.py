"""Exercise the actual first graded Antsolve basis next to the insulation edge."""

import csv
from pathlib import Path

import numpy as np
import torch

from experiments.physics.jacket.annulus import EPS, LENGTH, METAL, RATIO
from antsolve.solvers import ends, sinusoidal
from antsolve.solvers.kernels import _wire_plan
from antsolve.solvers.problem import Sampling, Wires

from .variational import Mesh, Sleeve, bounds


def rim(n):
    """Extract the original sinusoidal coefficients in metal-radius units."""

    def point(z):
        return torch.tensor([0, 0, z], dtype=torch.float64)

    radius = torch.tensor(METAL, dtype=torch.float64)
    wire = Wires((point(0), point(LENGTH)), ((0, 1),), (radius,))
    cuts = ends.graded(wire, Sampling((n,), (1,) * n), False, ())
    plan, g = _wire_plan(wire, cuts, 299.8e6 * 0.435 / LENGTH, integrated=True)
    trial = sinusoidal.open_trial(plan, g)[:, :, 0].real.numpy()
    used = (trial != 0).any(axis=1)
    k = sinusoidal.K * METAL / float(g.wavelength)
    lengths = g.length[used].numpy() * float(g.wavelength) / METAL
    return np.r_[0, np.cumsum(lengths)], trial[used], k


def interpolate(mesh, coefficients, k):
    """Cubic trace and a bound on its derivative error in the energy norm."""
    trace = np.zeros(3 * (len(mesh.z) - 1) + 1)
    knots = mesh.knots
    total = error = 0.0
    u, w = np.polynomial.legendre.leggauss(12)
    for j, (a, b, c) in enumerate(coefficients):
        lo, hi = knots[j : j + 2]
        half = (hi - lo) / 2
        derivative = k * (b * np.cos(k * half * u) - c * np.sin(k * half * u))
        total += half * (w @ derivative**2)
        # Segments meet at a common terminal value. Include any tiny
        # numerical disagreement between traces in the interpolation error.
        for i in range(*np.searchsorted(mesh.z, [lo, hi])):
            left, right = mesh.z[i : i + 2]
            h = right - left
            t = k * (np.linspace(left, right, 4) - (lo + half))
            exact = a + b * np.sin(t) - 2 * c * np.sin(t / 2) ** 2
            local = trace[3 * i : 3 * i + 4]
            local[1:] = exact[1:]
            if right == knots[-1]:
                local[-1] = 0.0
            mismatch = np.max(abs(local - exact))
            fourth = k**4 * (abs(b) + abs(c))
            value = fourth * (h / 2) ** 4 / 24 + mismatch
            slope = fourth * (h / 2) ** 3 / 6 + 30 * value / h
            error += h * slope**2

    # Schur bound for the ring convolution on this compact support.
    width = knots[-1] - knots[0]
    return trace[:, None], total, np.sqrt((1 + np.log1p(width / 2)) * error)


def evaluate(n):
    knots, coefficients, k = rim(n)
    sleeves = {
        "coated": [Sleeve(-np.inf, np.inf, RATIO, EPS)],
        "flush": [Sleeve(0, np.inf, RATIO, EPS)],
        "stripped": [Sleeve(knots[1], np.inf, RATIO, EPS)],
    }
    mesh = Mesh.build(knots, sleeves["stripped"], cuts=32)
    trace, norm, error = interpolate(mesh, coefficients, k)
    row = dict(
        intervals=n,
        support=knots[-1],
        strip=knots[1],
        derivative_norm_sq=norm,
        interpolation_norm_bound=error,
    )
    for name, material in {"air": [], **sleeves}.items():
        pair = bounds(mesh, material, trace=trace)
        row[name + "_low"] = max(0, np.sqrt(pair.lower.item()) - error) ** 2 / norm
        row[name + "_high"] = (np.sqrt(pair.upper.item()) + error) ** 2 / norm
    return row


if __name__ == "__main__":
    with Path(__file__).with_suffix(".csv").open("w", newline="") as f:
        for i, n in enumerate([21, 81]):
            row = evaluate(n)
            if not i:
                writer = csv.DictWriter(f, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            print(
                f"{n} intervals  flush {row['flush_low']:.8f} to {row['flush_high']:.8f}",
                flush=True,
            )
