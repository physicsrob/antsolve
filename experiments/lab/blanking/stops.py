"""Check every sampled stop against the first zero and a conductance reading."""

import csv
from math import pi
from pathlib import Path
import sys

import numpy as np

from experiments.lab.fixture.check import read, zero
from .metrics import crossing
from .window import responses, sample

PUBLISHED = read(Path(__file__).resolve().parents[1] / "fixture" / "trace.csv")
_, LOW, HIGH = zero(PUBLISHED)
PEAK = max((p for p in PUBLISHED if p.part == "G"), key=lambda p: p.y)


def controls(path, resolution):
    t, v, i = sample(path, resolution)
    # At 129 frequencies covering the plotted horizontal allowance, keep
    # both Fourier integrals for each of the sampled record lengths.
    grid = np.linspace(PEAK.x - PEAK.dx, PEAK.x + PEAK.dx, 129)
    phase = np.exp(-2j * pi * np.outer(grid, t))

    def cumulative(arr):
        return np.cumsum((arr[..., 1:] + arr[..., :-1]) / 2, axis=-1) / resolution

    drive, current = cumulative(phase * v), cumulative(phase * i)
    # For any x no farther than h/2 from a grid point, the change in a
    # Fourier coefficient is bounded by pi*h times the first absolute
    # moment. Apply this separately to numerator and denominator.
    margin = pi * (grid[1] - grid[0])
    dv, di = [margin * cumulative(abs(t * y)) for y in (v, i)]
    for decay, stop, curve in responses(path, resolution):
        if decay:
            continue
        ix = int((stop + 6) * resolution) - 1
        nearest = current[:, ix] / drive[:, ix]
        floor = abs(drive[:, ix]) - dv[ix]
        if floor.min() <= 0:
            raise ArithmeticError("input transform is too small to bound")
        bound = (di[ix] + abs(nearest) * dv[ix]) / floor
        upper = float(max(nearest.real + bound))

        # Re-evaluate the Fourier sums directly at the zero rather than
        # infer a steep crossing from a sparsely sampled plot.
        cut = ix + 2
        weights = np.ones(cut)
        weights[[0, -1]] = 0.5
        s = t[:cut]

        def evaluate(x):
            w = weights * np.exp(-2j * pi * x * s)
            derivative = -2j * pi * s * w
            denominator = w @ v[:cut]
            y = (w @ i[:cut]) / denominator
            dy = (derivative @ i[:cut] - y * (derivative @ v[:cut])) / denominator
            return y, dy

        estimate = crossing(curve)
        x = estimate
        for _ in range(3):
            y, dy = evaluate(x)
            x -= y.imag / dy.imag
        y, dy = evaluate(x)
        if not abs(y.imag) < 1e-9 or dy.imag >= 0 or abs(x - estimate) > 0.001:
            raise ArithmeticError("unresolved crossing")
        yield stop, x, x - estimate, y.real, upper


def generate(directory):
    with (directory / "stops.csv").open("w", newline="") as file:
        write = csv.writer(file, lineterminator="\n")
        write.writerow(("band", "stop", "x", "interpolation_step", "G_zero_mS", "G_upper_mS"))
        for band, resolution in (("pilot", 64), ("fine", 128)):
            data = list(controls(directory / f"{band}.csv", resolution))
            for row in data:
                write.writerow((band, *row))
            selected = [r for r in data if LOW <= r[1] <= HIGH]
            print(
                band,
                "x band",
                LOW,
                HIGH,
                "eligible",
                len(selected),
                "G limit",
                PEAK.y - PEAK.dy,
                "largest upper",
                max(r[-1] for r in selected),
                "stop range",
                selected[0][0],
                selected[-1][0],
                flush=True,
            )


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
