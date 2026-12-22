"""Compare a measured current profile and check the tangent power balance."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .model import FOOT, Fixture, Grid, solve
from .power import evaluate

# QEX January/February 2009, Part 2, Fig. 2. Centres of the 12 square
# measurement markers after pdftocairo -f 2 -l 2 -svg part2.pdf part2.svg.
MARKERS = [
    (341.251, 205.985),
    (352.986, 217.208),
    (370.703, 231.551),
    (388.363, 238.192),
    (406.277, 236.031),
    (423.880, 224.722),
    (441.384, 203.333),
    (459.481, 181.566),
    (477.071, 156.381),
    (495.001, 134.239),
    (512.404, 117.807),
    (530.575, 110.287),
]


def readings():
    x, y = np.array(MARKERS).T
    feet = (x * 0.999237 - 334.660556) * 35 / (541.514265 - 334.660556)
    amplitude = (663.99627 - (773.704831 - y * 0.999237)) * 1.4 / (663.99627 - 530.899962)
    return feet, amplitude


def profile(directory):
    feet, amplitude = readings()
    # The final marker centre reads 33.08 ft on a nominal 33 foot wire.
    # Use integer foot positions. Keep the raw projection alongside them.
    positions = feet.round()
    if max(abs(feet - positions)) > 0.1:
        raise ArithmeticError("ambiguous probe position")
    data = dict(
        projected_ft=feet, sample_ft=positions, plot=amplitude, read=amplitude / amplitude[0]
    )
    for name, grid, clearance in [
        ("nominal", Grid(), 0),
        ("refined", Grid(128), 0),
        ("lift_0p5_mm", Grid(), 0.0005),
        ("lift_2_mm", Grid(), 0.002),
        ("lift_10_mm", Grid(), 0.010),
    ]:
        solution = solve(Fixture(vertical_m=34 * FOOT, lift_m=clearance), grid)
        samples = np.interp(positions * FOOT, solution.radial.edges, solution.current_r)
        data[name] = abs(samples / samples[0])
    with (directory / "current.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(data)
        for row in zip(*data.values(), strict=True):
            writer.writerow(f"{v:.9g}" for v in row)


def power(directory):
    solution = solve()
    with (directory / "power.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            (
                "cutoff",
                "fine",
                "accepted_W",
                "sky_W",
                "propagating_W",
                "static_W",
                "remainder_W",
                "balance",
            )
        )
        for cutoff, fine in [(64, False), (128, False), (256, False), (256, True)]:
            p = evaluate(solution, cutoff=cutoff, fine=fine)
            data = (p.accepted, p.sky, p.propagating, p.static, p.remainder, p.balance)
            writer.writerow([cutoff, int(fine)] + [f"{v:.12g}" for v in data])
            file.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    power(args.output)
    profile(args.output)


if __name__ == "__main__":
    main()
