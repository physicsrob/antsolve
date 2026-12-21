"""Predeclared electrical quarter-wave holdout from Hynes and Vaughan, Table 2."""

from argparse import ArgumentParser
import csv
from pathlib import Path

from experiments.lab.coax.fixture import Fixture

from .curve import value
from .disk import Disk


def predict():
    for pin in (0.625, 0.5):
        wall = pin * (2.095 / 0.625) / 1000
        geo = Fixture(
            height=0.125, rod=0.0005, pin=pin / 1000, wall=wall, jacket=wall, eps=1.0, fill=2.1
        )
        for radius in (100, 187, 300, 450):
            levels = (1, 2) if pin == 0.625 and radius in (100, 450) else (1,)
            for level in levels:
                model = Disk(radius / 1000, level, geometry=geo)
                row = model.solve(0.5)
                # Physical monopole voltage / current. The extension to
                # image dipole Z in the coated comparison is inapplicable.
                z = 500 / value(row)
                yield dict(
                    radius_mm=radius,
                    pin_mm=pin,
                    level=level,
                    R_ohm=z.real,
                    X_ohm=z.imag,
                    n=row["n"],
                    residual=row["residual"],
                    balance=row["balance"],
                )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("target", type=Path)
    args = cli.parse_args()
    args.target.parent.mkdir(parents=True, exist_ok=True)
    with args.target.open("x", newline="") as f:
        writer = None
        for row in predict():
            if writer is None:
                writer = csv.DictWriter(f, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            print(
                row["pin_mm"],
                row["radius_mm"],
                row["level"],
                f"{row['R_ohm']:.5f} {row['X_ohm']:+.5f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
