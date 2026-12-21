"""Reproduce fixed-voltage differences, power accounting and independent mesh changes."""

import argparse
import csv
from math import hypot, isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLOORS = {"dZ": 0.01, "dy_Z": 0.1, "dF": 1e-6, "heat": 1e-9}
LIMITS = {"dZ": 1.0, "dy_Z": 3.0, "dF": 2.0, "heat": 1.0}


def number(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def metrics(row):
    return {
        "dZ": (number(row, "dZ"),),
        "dy_Z": (number(row, "dy_Z"),),
        "dF": (number(row, "dP"), number(row, "dQ")),
        "heat": (float(row["heat_W"]),),
    }


def compare(trial, fine):
    """Relative differences in percent. The two field polarizations share one denominator."""
    measured = metrics(trial)
    errors = {}
    for label, values in metrics(fine).items():
        norm = hypot(*(abs(x) for x in values))
        distance = hypot(*(abs(a - b) for a, b in zip(values, measured[label], strict=True)))
        if not (isfinite(norm) and isfinite(distance)):
            raise ValueError("nonfinite data")
        errors[label] = 100 * distance / max(norm, FLOORS[label])
    return errors


def validate(row):
    if any(not isfinite(float(v)) for k, v in row.items() if k != "refinement"):
        raise ValueError("nonfinite numerical record")
    z = number(row, "air_Z") + number(row, "dZ")
    feed, rad, heat = (float(row[k]) for k in ("feed_W", "radiated_W", "heat_W"))
    if min(feed, rad, heat) <= 0 or not isclose(feed, (0.5 / z).real, rel_tol=1e-10):
        raise ValueError("check power signs and the fixed-voltage impedance")
    balance = (rad + heat - feed) / feed
    if not isclose(balance, float(row["imbalance"]), abs_tol=1e-12) or abs(balance) >= 1e-3:
        raise ValueError("check coherent radiation and heat")
    if not isclose(heat, float(row["extinction_W"]) - float(row["scattered_W"]), rel_tol=1e-7):
        raise ValueError("local material work mismatch")
    if not 0 <= float(row["residual"]) < 1e-8 or not 0 <= float(row["reaction_error_ohm"]) < 1e-7:
        raise ValueError("check metal feedback and residuals")


def load(path=HERE / "wall.csv"):
    result = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            tag = row["refinement"]
            if tag in result:
                raise ValueError("duplicate row")
            validate(row)
            result[tag] = row
    return result


def check(rows):
    fine = rows["fine"]
    errors = {tag: compare(r, fine) for tag, r in rows.items() if tag != "fine"}
    passed = True
    for name, limit in LIMITS.items():
        maximum, tag = max((e[name], tag) for tag, e in errors.items())
        print(f"{name} maximum change {maximum:.5f}% on {tag}, limit {limit / 2:.2f}%")
        passed &= maximum < limit / 2
    if not passed:
        raise AssertionError("one or more wall controls remain unresolved")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path, nargs="?", default=HERE / "wall.csv")
    args = cli.parse_args()
    check(load(args.table))
