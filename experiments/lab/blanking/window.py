"""Vary record duration and weighting with an unchanged physical source."""

import csv
from math import pi
from pathlib import Path
import sys

import numpy as np

from .metrics import GRID, crossing

WIDTH = 1.5e9 * 0.2032 / 299792458
STOPS = [5, 10, 15, 20, 30, 40]


def sample(path, resolution):
    spectrum = np.genfromtxt(path, delimiter=",", names=True)
    x = spectrum["x"]
    period = round(1 / x[1])
    if x[-1] != 1.375 or not np.array_equal(x, np.arange(len(x)) / period):
        raise ValueError("incomplete spectrum")
    n = period * resolution
    # Periodic extension of exp[-(width*t)^2], centred at t=0.
    drive = np.sqrt(pi) / WIDTH * np.exp(-((pi * x / WIDTH) ** 2))
    voltage = np.fft.irfft(drive, n) * resolution
    current = np.fft.irfft(drive * (spectrum["G_mS"] + 1j * spectrum["B_mS"]), n) * resolution
    index = np.arange(-6 * resolution, 40 * resolution + 1)
    t = index / resolution
    if np.max(abs(voltage[index] - np.exp(-((WIDTH * t) ** 2)))) > 1e-8:
        raise ValueError("band-limited input differs from the Gaussian")
    return t, voltage[index], current[index]


def responses(path, resolution):
    t, v, i = sample(path, resolution)
    phase = np.exp(-2j * pi * np.outer(GRID, t))
    for decay in (0, 5, 10, 20):
        weight = phase if not decay else phase * np.exp(-t / decay)

        def integrate(samples):
            y = weight * samples
            return np.cumsum((y[:, 1:] + y[:, :-1]) / 2, axis=1) / resolution

        # The grid is zero based at t=-6. One interval fewer than nodes.
        ratio = integrate(i) / integrate(v)
        stops = [40] if decay else [n / 8 for n in range(5 * 8, 40 * 8 + 1)]
        for stop in stops:
            ix = int((stop + 6) * resolution) - 1
            yield decay, stop, dict(zip(GRID, ratio[:, ix], strict=True))


def generate(directory):
    with (directory / "window.csv").open("w", newline="") as file:
        rows = csv.writer(file, lineterminator="\n")
        rows.writerow(("band", "time_samples", "decay", "stop", "x", "G_mS", "B_mS"))
        for name, resolution in [("pilot", 64), ("fine", 128)]:
            for decay, stop, curve in responses(directory / f"{name}.csv", resolution):
                if stop in STOPS:
                    for x, y in curve.items():
                        rows.writerow((name, resolution, decay, stop, x, y.real, y.imag))
                    print(name, decay, stop, crossing(curve), flush=True)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
