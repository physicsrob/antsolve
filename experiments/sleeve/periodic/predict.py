"""Freeze the correction from bare data before reading the coated controls."""

from argparse import ArgumentParser
from pathlib import Path

from experiments.assembly.records import complex_columns, save

from .check import A, B, pair, read
from .check_loop import numbers
from .circle import EPS, K
from .curvature import prediction


def calculate(row):
    source = numbers(row)
    radius = source["R_m"]
    bare = pair(source, "bare")
    current = [pair(source, name) for name in ("cos", "cos2", "cos3", "cos4")]

    def run(mode, steps):
        flat, bend, slopes = prediction(A, B, radius, K, EPS, bare, current[:mode], steps=steps)
        return dict(
            **complex_columns("profile", flat[0].item()),
            **complex_columns("curve", bend[0].item()),
            profile_W=flat[1].item(),
            curve_W=bend[1].item(),
            **complex_columns("slope", slopes[0].item()),
            heat_W=slopes[1].item(),
        )

    for modes, steps in ((2, 48), (2, 96), (4, 48)):
        yield dict(R_m=radius, modes=modes, steps=steps, **run(modes, steps))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    save(args.output, [result for row in read(args.source) for result in calculate(row)])
