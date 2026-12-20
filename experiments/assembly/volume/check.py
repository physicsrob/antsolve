"""Replay the two-cube reference checks with the Python standard library."""

import csv
from math import hypot, isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
# CSV names, minimum denominator in SI units and maximum discrepancy in percent.
METRICS = {
    "dZ": (("dZ",), 0.01, 1.0),
    "dF": (("dP", "dQ"), 1e-5, 2.0),
    "dx_Z": (("dx_Z",), 0.1, 3.0),
    "dx_F": (("dx_P", "dx_Q"), 0.001, 3.0),
    "dx_B_Z": (("dx_B_Z",), 0.1, 3.0),
    "dx_B_F": (("dx_B_P", "dx_B_Q"), 0.001, 3.0),
    "deps_A_Z": (("deps_A_Z",), 0.01, 3.0),
    "deps_A_F": (("deps_A_P", "deps_A_Q"), 1e-5, 3.0),
    "deps_B_Z": (("deps_B_Z",), 0.01, 3.0),
    "deps_B_F": (("deps_B_P", "deps_B_Q"), 1e-5, 3.0),
    "heat_A": (("heat_A_W",), 1e-6, 1.0),
    "heat_B": (("heat_B_W",), 1e-6, 1.0),
}
NOMINAL_ONLY = ("B_only", "B_added", "interaction")
FLOORS = {label: floor for label, (_, floor, _) in METRICS.items()} | dict.fromkeys(
    NOMINAL_ONLY, 0.01
)
LIMITS = {label: limit for label, (_, _, limit) in METRICS.items()} | dict.fromkeys(
    NOMINAL_ONLY, 1.0
)
CENTERS = {
    "nominal": ((-0.075, 0.025, 0.155), (-0.075, 0.025, 0.055)),
    "reserved": ((-0.075, 0.025, 0.155), (-0.065, -0.015, 0.055)),
}
EPS = (2 - 0.2j, 3 - 0.1j)


def number(row, key):
    if key.endswith("_W"):
        return float(row[key])
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def direct(row):
    """Change in complex AB impedance when both direct paths are restored."""
    return number(row, "air_Z") + number(row, "dZ") - number(row, "omit_Z")


def metrics(row):
    result = {label: tuple(number(row, k) for k in keys) for label, (keys, _, _) in METRICS.items()}
    zero = number(row, "air_Z")
    added = zero + number(row, "dZ") - number(row, "A_Z")
    alone = number(row, "B_Z") - zero
    return result | {"B_only": (alone,), "B_added": (added,), "interaction": (added - alone,)}


def compare(trial, fine):
    """Percentage changes using the same denominator for both field components."""
    result = {}
    measured = metrics(trial)
    for label, ref in metrics(fine).items():
        scale = max(FLOORS[label], hypot(*(abs(x) for x in ref)))
        err = hypot(*(abs(y - x) for y, x in zip(measured[label], ref, strict=True)))
        if not (isfinite(err) and isfinite(scale)):
            raise ValueError(f"nonfinite {label} comparison")
        result[label] = 100 * err / scale
    return result


def validate(row):
    if not all(isfinite(float(v)) for k, v in row.items() if k not in {"case", "refinement"}):
        raise ValueError("nonfinite data")
    for label, center, eps in zip("AB", CENTERS[row["case"]], EPS, strict=True):
        for axis, expected in zip("xyz", center, strict=True):
            if float(row[f"{label}_{axis}_m"]) != expected:
                raise ValueError(f"wrong {label} location")
        if number(row, f"{label}_eps") != eps:
            raise ValueError(f"wrong {label} material")
    feed, rad, a, b = (number(row, k) for k in ("feed_W", "radiated_W", "heat_A_W", "heat_B_W"))
    if min(feed, rad, a, b) <= 0:
        raise ValueError("invalid power signs")
    z = number(row, "air_Z") + number(row, "dZ")
    if not isclose(feed, (0.5 / z).real, rel_tol=1e-10):
        raise ValueError("impedance and accepted power disagree")
    imbalance = (rad + a + b - feed) / feed
    if not isclose(imbalance, float(row["imbalance"]), abs_tol=1e-12) or abs(imbalance) >= 1e-3:
        raise ValueError("check coherent radiated power and both internal loss integrals")
    if not 0 <= float(row["residual"]) < 2e-9:
        raise ValueError("large linear solve residual")


def load(case, folder=HERE):
    result = {}
    with (folder / f"{case}.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            label = row["refinement"]
            if row["case"] != case or label in result:
                raise ValueError("wrong case or duplicate row")
            validate(row)
            result[label] = row
    if not {"fine", "voxel", "metal", "sample"} <= set(result):
        raise ValueError("missing controls")
    groups = {
        "voxel": ("cells",),
        "sample": ("cheb", "field", "mutual"),
        "metal": ("axial", "around", "sheet", "metal_dof"),
    }
    for tag in groups:
        for name, keys in groups.items():
            changed = any(result[tag][k] != result["fine"][k] for k in keys)
            if changed != (tag == name):
                raise ValueError(f"incorrect {name} variation in {tag}")
    return result


def check(case, rows):
    fine = rows["fine"]
    errors = {tag: compare(row, fine) for tag, row in rows.items() if tag != "fine"}
    failed = []
    for label, limit in LIMITS.items():
        largest, cause = max((r[label], k) for k, r in errors.items())
        diagnostic = case == "reserved" and label in NOMINAL_ONLY
        print(
            f"{case} {label} moved by at most {largest:.5f}% on {cause}",
            "(diagnostic)" if diagnostic else "",
        )
        if not diagnostic and largest >= limit / 2:
            failed.append(label)
    if case == "nominal":
        for name, fn in (
            ("direct", direct),
            ("interaction", lambda r: metrics(r)["interaction"][0]),
        ):
            value = fn(fine)
            change = max(abs(fn(row) - value) for row in rows.values())
            print(f"{name} {abs(value):.6f} Ω, largest movement {change:.6f} Ω")
            if abs(value) <= 5 * change:
                failed.append(name + " signal")
    if failed:
        raise AssertionError(f"unresolved {case} {', '.join(failed)}")


def compare_previous(rows):
    """Recover the previous single cube with B present as empty voxels."""
    errors = {}
    for tag, data in rows.items():
        origin = "fine" if tag == "voxel" else tag
        path = HERE.parents[1] / "joint/reference" / (origin + ".csv")
        with path.open(newline="") as stream:
            previous = next(
                r
                for r in csv.DictReader(stream)
                if r["case"] == "nominal" and r["refinement"] == tag
            )
        for dim in ("Z", "P", "Q"):
            air = "air_" + dim
            exact = number(previous, air) + number(previous, "d" + dim)
            errors[tag, dim] = max(
                abs(number(data, "A_" + dim) - exact),
                abs(number(data, air) - number(previous, air)),
            )
        if errors[tag, "Z"] >= 1e-8 or max(errors[tag, "P"], errors[tag, "Q"]) >= 1e-10:
            raise AssertionError(f"nominal single-body control moved on {tag}")
    print(
        f"largest single-body movement {max(e for (t, d), e in errors.items() if d == 'Z'):.2e} Ω, "
        f"{max(e for (t, d), e in errors.items() if d != 'Z'):.2e} V"
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=tuple(CENTERS))
    parser.add_argument("--folder", type=Path, default=HERE)
    args = parser.parse_args()
    rows = load(args.case, args.folder)
    if args.case == "nominal":
        compare_previous(rows)
    check(args.case, rows)
