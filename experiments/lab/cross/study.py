"""Generate independent reference data and cross-checks from the repository root."""

import argparse
import csv
from dataclasses import replace
from math import acosh, hypot, log, pi, sinh
from pathlib import Path

from . import check
from .fem import EPS0, GRIDS, Pair, fixtures, solve


def emit(directory, name, rows):
    with (directory / name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def flatten(name, data):
    row = {"case": name}
    for key in check.LIMITS:
        value = data[key]
        if key in check.COMPLEX:
            row[key + "_re"] = value.real
            row[key + "_im"] = value.imag
        else:
            row[key] = value
    return row | {k: data[k] for k in check.DIAGNOSTICS}


def air(pair):
    """Analytic answers at zero contrast, including an annular intensity integral."""
    a, b, r = pair.left.a, pair.left.b, pair.right.a
    width = acosh((pair.D**2 - a**2 - r**2) / (2 * a * r))
    f = a * r * sinh(width) / pair.D
    c = 2 * pi * EPS0 / width
    q = hypot(a, f) + f
    p = a**2 / q
    area = pi * log(((b**2 - p**2) * (q**2 - a**2)) / ((q**2 - b**2) * (a**2 - p**2)))
    return {"C": c, "dD": -c / (width * f), "deps1": EPS0 * area / width**2}


def controls(solutions):
    tests = []

    def record(name, actual, expected, tolerance=1e-7):
        tests.append(
            dict(
                control=name,
                actual_re=actual.real,
                actual_im=actual.imag,
                expected_re=expected.real,
                expected_im=expected.imag,
                tolerance=tolerance,
            )
        )

    cases = fixtures()
    for key in ("C", "dD"):
        record(f"bare_{key}", solutions["fine"]["bare"][key], air(cases["bare"])[key], 1e-9)

    # Retain the close geometry and mesh both annuli, with no material contrast.
    tight = cases["close"]
    transparent = Pair(replace(tight.left, eps=1), replace(tight.right, eps=1), tight.D)
    blank = solve(transparent, GRIDS["fine"])
    for key, expected in air(transparent).items():
        record(f"transparent_{key}", blank[key], expected)

    # Independently vary quadrature order and break the ordering of the two wires.
    extra = solve(tight, replace(GRIDS["fine"], extra=12))
    for key in ("C", "dD", "deps1", "H1", "H2"):
        record(f"quadrature_{key}", solutions["fine"]["close"][key], extra[key], 1e-8)

    grid = GRIDS["medium"]
    single = cases["one"]
    flipped = solve(Pair(single.right, single.left, single.D), grid)
    direct = solutions["medium"]["one"]
    for key in ("C", "dD", "H1"):
        record(f"reverse_{key}", direct[key], flipped["H2" if key == "H1" else key], 1e-9)

    def central(pair, vary, step):
        plus, minus = (solve(vary(pair, x), grid)["C"] for x in (step, -step))
        return (plus - minus) / (2 * step)

    pair = cases["unequal"]
    for key, step, vary in (
        ("dD", 1e-7, lambda p, x: replace(p, D=p.D + x)),
        ("deps1", 1e-3, lambda p, x: replace(p, left=replace(p.left, eps=p.left.eps + x))),
    ):
        for scale in (1, 0.5):
            record(
                f"central_{key}_{scale}",
                solutions["medium"]["unequal"][key],
                central(pair, vary, scale * step),
                2e-6,
            )
    return tests


def generate(directory):
    directory.mkdir(parents=True, exist_ok=True)
    solutions = {
        level: {name: solve(pair, grid) for name, pair in fixtures().items()}
        for level, grid in GRIDS.items()
    }
    emit(
        directory,
        "results.csv",
        [flatten(name, record) for name, record in solutions["fine"].items()],
    )
    emit(
        directory,
        "refinement.csv",
        [
            {"grid": level, **flatten(name, record)}
            for level in ("coarse", "medium")
            for name, record in solutions[level].items()
        ],
    )
    emit(directory, "controls.csv", controls(solutions))
    check.replay(directory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="CSV output directory")
    generate(parser.parse_args().directory)
