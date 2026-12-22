"""Sensitivity of Morita's current measurement to a finite pickup loop.

The moving probe and its supports are absent from the solve. Integrate
the undisturbed magnetic field on a radial rectangle. Retain the complex
signals before decomposing them into common and differential currents.
"""

from __future__ import annotations

import argparse
import csv
from math import cos, log1p, pi, sin, sqrt
from pathlib import Path

from . import rods

DEPTH = 0.002
WIDTH = 0.005
ORIENTATIONS = ("toward", "side", "away")
ANGLES = (0.0, pi / 2, pi)
# (mesh multiplier, highest azimuthal harmonic, loop quadrature order)
RUNS = {
    "nominal": (1, 1, 3),
    "refined": (2, 2, 3),
    "rule": (2, 2, 5),
    "angular": (2, 3, 3),
    "axial": (4, 2, 3),
}
SAVED = Path(__file__).with_name("pickup.csv")


def tem_factor(angle, radius=rods.RADIUS, spacing=rods.SPACING, depth=DEPTH):
    """Exact rectangular pickup / axial current on an infinite differential pair.

    Two interior filaments give a constant axial vector potential on each
    circle. The field integral between two radii is a log distance ratio.
    """
    far = spacing / 2 + sqrt((spacing / 2) ** 2 - radius**2)
    near = radius**2 / far

    def log_ratio(shift):
        x, y = radius - shift * cos(angle), shift * sin(angle)
        return 0.5 * log1p(depth * (2 * x + depth) / (x * x + y * y))

    return (log_ratio(near) - log_ratio(far)) / log1p(depth / radius)


def sample(field, heights, order):
    """Equivalent amperes with a single isolated wire as the calibration."""
    import numpy as np

    nodes, w = np.polynomial.legendre.leggauss(order)
    # Swapping which rod is driven leaves the slot at the same bearing
    # relative to its neighbour. Positive current is upward in both rods.
    phi = np.array((ANGLES, [pi - p for p in ANGLES]))
    radial = np.stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)), axis=-1)
    tangent = np.cross([0, 0, 1], radial)
    points = np.empty((2, len(ANGLES), len(heights), order, order, 3))
    r = rods.RADIUS + DEPTH * (nodes + 1) / 2
    points[...] = radial[:, :, None, None, None, :] * r[:, None, None]
    points[0, ..., 0] -= rods.SPACING / 2
    points[1, ..., 0] += rods.SPACING / 2
    points[..., 2] = np.asarray(heights)[:, None, None] + nodes * WIDTH / 2

    h = field(points.reshape(-1, 3)).reshape(points.shape)
    # Divide the flux by the flux per ampere of a lone straight wire.
    factor = (2 * pi * DEPTH / 4) / log1p(DEPTH / rods.RADIUS)
    return factor * np.einsum("abzijk,abk,i,j->abz", h, tangent, w, w)


def trials(runs=RUNS):
    """Recompute all three geometries, sharing solves between loop rules."""
    import torch

    for case in rods.HEIGHT:
        positions = rods.cuts(case)
        levels = [(0.0, 0.0), *positions]
        last = None
        for name in runs:
            mesh, m, order = RUNS[name]
            if (mesh, m) != last:
                tx = rods.surface(case, level=mesh, m=m)
                pair = rods.currents(case, tx)
                last = mesh, m
            with torch.no_grad():
                reading = sample(
                    lambda xyz: tx.near_field(xyz)[1].numpy(),
                    [z for _, z in levels],
                    order,
                )
            for i, orientation in enumerate(ORIENTATIONS):
                for j, (beta, _) in enumerate(levels):
                    row = {
                        "case": case,
                        "run": name,
                        "orientation": orientation,
                        "beta_z_rad": beta,
                    }
                    for label, value in (
                        ("feed", tx.current),
                        ("first", pair.first[j - 1] if j else None),
                        ("second", pair.second[j - 1] if j else None),
                        ("probe1", reading[0, i, j]),
                        ("probe2", reading[1, i, j]),
                    ):
                        for axis in ("real", "imag"):
                            row[f"{label}_{axis}_mA_V"] = (
                                ""
                                if value is None
                                else format(getattr(complex(value), axis) * 1000, ".12g")
                            )
                    yield row


def save(path, runs=RUNS):
    with path.open("x", newline="", encoding="ascii") as stream:
        writer = None
        for row in trials(runs):
            if writer is None:
                writer = csv.DictWriter(stream, tuple(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            if row["orientation"] == "away" and row["beta_z_rad"] == rods.cuts(row["case"])[-1][0]:
                print(row["case"], row["run"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="new CSV file for simulated probe signals")
    save(cli.parse_args().output)
