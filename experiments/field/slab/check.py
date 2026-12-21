"""Reproduce fixed-voltage differences, power accounting and independent mesh changes."""

import argparse
import csv
from math import hypot, isclose, isfinite, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLOORS = {"dZ": 0.01, "dy_Z": 0.1, "dF": 1e-6, "heat": 1e-9}
LIMITS = {"dZ": 1.0, "dy_Z": 3.0, "dF": 2.0, "heat": 1.0}
AXES = {
    "wire_axial": ("wire_level",),
    "wire_angular": ("wire_angular",),
    "wire_quadrature": ("wire_order",),
    "sampling": ("px", "py", "pz"),
    "mutual": ("mutual_axial", "mutual_angular", "mutual_ratio"),
    "voxel": ("n",),
    "cell_quadrature": ("self_order",),
}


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
            dimensions = ("x_m", "y_m", "z_m", "width_m", "thickness_m", "height_m")
            if tuple(float(row[k]) for k in dimensions) != (0, 0.301, 2.5, 1.2, 0.15, 2.4):
                raise ValueError("wrong center or dimensions")
            if number(row, "epsilon") != 4 - 0.2j:
                raise ValueError("wrong dielectric")
            result[tag] = row
    return result


def verify_axes(rows, *, pilot=False):
    expected = {"fine", "voxel", "coarse"} if pilot else {"fine", *AXES}
    if set(rows) != expected:
        raise ValueError("missing or unexpected controls")
    for name, row in rows.items():
        if name == "fine":
            continue
        changed = {
            group
            for group, columns in AXES.items()
            if any(row[k] != rows["fine"][k] for k in columns)
        }
        if changed != {"voxel" if pilot else name}:
            raise ValueError(f"wrong axes changed on {name}")


def verify_controls(path, fine, *, pilot=False):
    tests = {("receive_P", 0.0), ("receive_Q", 0.0)}
    if pilot:
        tests.update((("shift", 1e-4), ("shift", 5e-5), ("epsilon", 1e-3), ("epsilon", 5e-4)))
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            name, step = row["test"], float(row["step"])
            if (name, step) not in tests or not 0 <= float(row["residual"]) < 1e-8:
                raise ValueError("wrong control or large residual")
            tests.remove((name, step))
            if name.startswith("receive"):
                expected = number(fine, "air_" + name[-1]) + number(fine, "d" + name[-1])
            else:
                expected = number(fine, "dy_Z" if name == "shift" else "born_cell_Z")
            if not abs(number(row, "target") - expected) <= 1e-12:
                raise ValueError("control does not match fine mesh")
            err = abs(number(row, "value") - expected) / max(abs(expected), 1e-12)
            print(f"{name} at step {step:.2g} relative discrepancy {err:.3g}")
            if not err < (1e-7 if name.startswith("receive") else 5e-6):
                raise AssertionError("control unresolved")
    if tests:
        raise ValueError("missing control")


def verify_bare(rows):
    """Undo the old one-watt normalization before comparing the bare 1 V solution."""
    previous = HERE.parents[1] / "assembly/wirecheck/doublet.csv"
    axes = ("level", "angular", "order")
    with previous.open(newline="") as stream:
        controls = {
            tuple(int(row[k]) for k in axes): row
            for row in csv.DictReader(stream)
            if int(row["exchange"]) == 0
        }
    errors = []
    for row in rows.values():
        key = tuple(int(row["wire_" + k]) for k in axes)
        if key not in controls:
            continue
        ref = controls[key]
        voltage = sqrt(float(ref["accepted_w"]))
        dz = abs(number(row, "air_Z") - number(ref, "Z"))
        df = max(
            abs(number(row, "air_" + p) - voltage * number(ref, "F" + p.lower()))
            for p in ("P", "Q")
        )
        if dz > 1e-8 or df > 1e-10:
            raise AssertionError("bare wire response differs from the archived wire calculation")
        errors.append((dz, df))
    if errors:
        dz, df = map(max, zip(*errors, strict=True))
        print(f"{len(errors)} bare controls, maximum movement {dz:.3g} Ω and {df:.3g} V")


def check(rows, *, pilot=False):
    verify_axes(rows, pilot=pilot)
    fine = rows["fine"]
    errors = {tag: compare(r, fine) for tag, r in rows.items() if tag != "fine"}
    passed = True
    for name, limit in LIMITS.items():
        maximum, tag = max((e[name], tag) for tag, e in errors.items())
        print(f"{name} maximum change {maximum:.5f}% on {tag}, limit {limit / 2:.2f}%")
        passed &= maximum < limit / 2
    if not passed and not pilot:
        raise AssertionError("one or more wall controls remain unresolved")
    if pilot:
        print("The pilot is a convergence diagnostic only.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path, nargs="?", default=HERE / "wall.csv")
    cli.add_argument("--pilot", action="store_true")
    args = cli.parse_args()
    data = load(args.table)
    if not args.pilot:
        verify_bare(data)
    verify_controls(
        args.table.with_stem(args.table.stem + "-controls"), data["fine"], pilot=args.pilot
    )
    check(data, pilot=args.pilot)
