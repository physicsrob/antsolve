"""Replay the projected-vector error budget using the standard library."""

import csv
import math
from argparse import ArgumentParser
from pathlib import Path

from ..axial.check import GRIDS, HERE as AXIAL, read, require, stationary

HERE = Path(__file__).parent
PARTS = ("profile_z", "range_z", "self_z", "profile_r", "range_r", "outgoing")


def value(row, key):
    return complex(float(row[key + "_R"]), float(row[key + "_X"]))


def reference():
    full = read(AXIAL / "wide.csv", GRIDS["wide"])["fine"]
    shift = stationary(full["lossy"]) - stationary(full["bare"])
    path = HERE.parent / "dynamic" / "results.csv"
    with path.open(newline="") as stream:
        (pair,) = [
            row
            for row in csv.DictReader(stream)
            if (row["name"], row["grid"], row["reach"], row["case"])
            == ("wide", "fine", "20", "lossy")
        ]
    return shift, shift + value(pair, "hybrid") - value(pair, "full")


def budget(row, change, target, electrostatic):
    error = value(row, "routed") - value(row, "bare") - target
    control = value(row, "static") - value(row, "bare") - electrostatic
    terms = [value(row, part) for part in PARTS]
    direct = sum(terms)
    revised = value(change, "routed") - value(change, "corrected")
    hidden = value(change, "hidden")
    retained = revised - value(change, "fixed") - hidden
    return dict(
        error=error,
        **dict(zip(PARTS, terms, strict=True)),
        direct=direct,
        control=control,
        discrepancy=error - direct,
        hidden=hidden,
        variance=value(change, "variance"),
        retained=retained,
        re_solve=-revised,
        remainder=error - direct - control - hidden - retained,
    )


def replay(folder):
    with (folder / "results.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    with (folder / "relax.csv").open(newline="") as stream:
        changes = list(csv.DictReader(stream))
    expected = [("edge", 2, 6, 14), ("edge", 3, 9, 18), ("close", 2, 9, 18)]
    grids = [(r["grid"], int(r["degree"]), int(r["radial"]), int(r["spacing"])) for r in rows]
    require(grids == expected, "unexpected meshes")
    require([r["grid"] for r in changes] == ["edge", "close"], "missing response")
    target, baseline = reference()
    results = []
    for row in rows:
        grid, degree = row["grid"], row["degree"]
        change = changes[0] if grid == "edge" else changes[1]
        require(
            all(
                math.isfinite(float(x))
                for data in (row, change)
                for k, x in data.items()
                if k != "grid"
            ),
            f"nonfinite {grid}",
        )
        require(abs(float(row["power_check"])) < 1e-6, f"projected power {grid}")
        require(abs(value(row, "routed") - value(change, "routed")) < 1e-7, f"base Z {grid}")
        require(abs(value(row, "profile_z") - value(change, "fixed")) < 1e-7, f"local term {grid}")
        if degree == "3":
            for key in ("cosine_check", "axial_check", "radial_check"):
                require(0 <= float(row[key]) < 1e-6, key)
        result = budget(row, change, target, baseline)
        require(abs(result["variance"] - result["hidden"]) < 1e-5, "radial variance")
        require(abs(result["retained"]) < 1e-6, "retained response")
        require(abs(result["remainder"]) < 1e-5, "unexplained shift")
        results.append(result)
        print(grid, degree, "in mΩ")
        for name, delta in result.items():
            print(f"  {name:<10} {1000 * delta:+.6f}")
    for other in (results[0], results[-1]):
        for part in PARTS + ("direct",):
            require(abs(other[part] - results[1][part]) < 1e-5, f"unstable {part}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    replay(parser.parse_args().folder)
