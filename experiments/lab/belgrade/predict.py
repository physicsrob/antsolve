"""Predict full monopole admittance at the mouth of the line. Write a new file only."""

import csv
from math import isfinite
from pathlib import Path
import sys

from ..coax.fixture import Domain, Fixture

GRID = range(405, 626, 5)
FINE = (405, 475, 525, 575, 625, 452.5, 502.5, 552.5, 602.5)


def solve(domain, frequency):
    result = domain.solve(2 * domain.geo.height * frequency / 299.8)
    # The OSU study reported Y for the *image dipole* at the same junction.
    y = 2000 * result["Y"]
    gamma = result["gamma"]
    if not isfinite(abs(y)) or abs((1 - gamma) / (1 + gamma) - domain.geo.z0 * y / 1000) > 1e-10:
        raise ArithmeticError("TEM admittance conversion failed")
    return (
        frequency,
        y.real,
        y.imag,
        result["n"],
        result["residual"],
        result["accepted"],
        result["radiated"],
    )


def rows():
    for name, eps in (("bare", 1.0), ("coated", 2.1)):
        geometry = Fixture(
            height=0.1262,
            rod=0.003,
            pin=0.003,
            jacket=0.005,
            start=0.0261,
            wall=0.0069,
            fill=1,
            eps=eps,
        )
        mesh = Domain(geometry, 1)
        last = zero = None
        for f in GRID:
            point = solve(mesh, f)
            yield (name, 1, *point)
            if zero is None and last and last[1] > 0 >= point[2]:
                resistance = 1 / complex(point[1], point[2])
                zero = last[0] - (f - last[0]) * last[2] / (resistance.imag - last[2])
            last = (f, point[2], (1 / complex(point[1], point[2])).imag)
        print(name, "predicted falling zero, MHz", zero, flush=True)
        fine = Domain(geometry, 2)
        for f in (*FINE, zero):
            if f is not None:
                yield (name, 2, *solve(fine, f))


def save(path):
    with path.open("x", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            (
                "case",
                "level",
                "MHz",
                "G_mS",
                "B_mS",
                "unknowns",
                "residual",
                "accepted_W",
                "radiated_W",
            )
        )
        for row in rows():
            writer.writerow(row)
            handle.flush()


if __name__ == "__main__":
    save(Path(sys.argv[1]))
