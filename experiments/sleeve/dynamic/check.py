"""Check jacket propagation measurements with the standard library."""

import csv
import math
from argparse import ArgumentParser
from pathlib import Path

from ..axial.check import ALTERNATE, GRIDS, REFERENCE, read, require, stationary, z

HERE = Path(__file__).parent


def runs():
    for name in ("wide", "short", "long"):
        yield name, ALTERNATE[name], 20, "lossy"
        yield name, REFERENCE[name], 10, "lossy"
        yield name, REFERENCE[name], 20, "lossy"
    yield "wide", "fine", 20, "lossless"


def value(row, key):
    return complex(row[key + "_R"], row[key + "_X"])


def difference(row):
    return value(row, "hybrid") - value(row, "full")


def check(path):
    records = {}
    with path.open(newline="") as stream:
        for record in csv.DictReader(stream):
            name, grid = record.pop("name"), record.pop("grid")
            reach, case = int(record.pop("reach")), record.pop("case")
            key = (name, grid, reach, case)
            require(key not in records, f"duplicate {key}")
            data = {key: float(v) for key, v in record.items()}
            require(all(map(math.isfinite, data.values())), f"nonfinite {key}")
            records[key] = data
    require(set(records) == set(runs()), "unexpected experiment list")

    for key, row in records.items():
        name, grid, reach, case = key
        target = read(HERE.parent / "axial" / f"{name}.csv", GRIDS[name])[grid][case]
        # Compare the same 1 A fields by undoing each voltage normalization.
        expected = target["heat_W"] * abs(z(target)) ** 2
        actual = row["full_W"] * abs(value(row, "full")) ** 2
        require(abs(value(row, "full") - stationary(target)) < 1e-6, f"{key} Maxwell Z")
        require(math.isclose(actual, expected, rel_tol=2e-5), f"{key} Maxwell heat")
        require(0 <= row["residual"] < 1e-4, f"{key} field residual")
        delta = difference(row)
        require(abs(value(row, "fixed") - delta) < 1e-3 * abs(delta), f"{key} current response")
        require(0 < delta.imag < row["axial_X"], f"{key} axial contribution")
        for parts in (("radial", "axial"), ("drive", "arm", "tip")):
            error = sum(value(row, p) for p in parts) - delta
            require(abs(error) < 1e-6, f"{key} reaction mismatch for {parts}")
        if case == "lossless":
            require(row["hybrid_W"] == row["full_W"] == 0, "lossless heat")
            continue
        require(0 < row["full_W"] < row["hybrid_W"], f"{key} heat sign")
        main = records[name, REFERENCE[name], 20, "lossy"]
        require(abs(difference(main) - delta) < 5e-6, f"{key} change with refinement")
        require(abs(main["hybrid_W"] / row["hybrid_W"] - 1) < 3e-5, f"{key} heat refinement")
        if grid == REFERENCE[name] and reach == 20:
            bias = 100 * (row["hybrid_W"] / row["full_W"] - 1)
            print(f"{name} static minus full {1e3 * delta:.6f} mΩ, heat {bias:+.6f}%")
    wide = records["wide", "fine", 20, "lossy"]
    require(wide["full_X"] < 0 < wide["hybrid_X"], "near-resonant reactance")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", default=HERE / "results.csv")
    check(parser.parse_args().input)
