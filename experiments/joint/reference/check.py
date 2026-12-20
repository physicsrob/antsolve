"""Audit volume reference data by recomputing the precommitted comparisons."""

import argparse
import csv
from math import hypot, isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
# Keys, minimum denominator in SI units, percentage discrepancy limit.
METRICS = {
    "dZ": (("dZ",), 1e-2, 1.0),
    "dF": (("dP", "dQ"), 1e-5, 2.0),
    "dx_Z": (("dx_Z",), 0.1, 3.0),
    "dx_F": (("dx_P", "dx_Q"), 0.001, 3.0),
    "deps_Z": (("deps_Z",), 1e-2, 3.0),
    "deps_F": (("deps_P", "deps_Q"), 1e-5, 3.0),
    "heat": (("heat_W",), 1e-6, 1.0),
}
FLOORS = {label: floor for label, (_, floor, _) in METRICS.items()}
LIMITS = {label: limit for label, (_, _, limit) in METRICS.items()}
EXPECTED = {
    "nominal": (-0.075, 0.025, 0.155),
    "reserved": (-0.070, -0.045, -0.170),
}


def number(row, key):
    if key == "heat_W":
        return float(row[key])
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def metrics(row):
    """Scalar and two-polarization quantities in the agreed ordering."""
    return {label: tuple(number(row, k) for k in keys) for label, (keys, _, _) in METRICS.items()}


def compare(trial, fine):
    """Return reproducible per-quantity percentage discrepancies."""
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
    accepted, radiated, heat = (float(row[k]) for k in ("feed_W", "radiated_W", "heat_W"))
    if not (radiated > 0 and accepted > 0 and heat >= 0):
        raise ValueError("invalid power signs")
    z = number(row, "dZ") + number(row, "air_Z")
    if not isclose(accepted, (0.5 / z).real, rel_tol=1e-10):
        raise ValueError("impedance and accepted power disagree")
    residual = (radiated + heat - accepted) / accepted
    if not isclose(residual, float(row["imbalance"]), abs_tol=1e-12) or abs(residual) >= 1e-3:
        raise ValueError("check radiated power and heating")
    if float(row["residual"]) >= 2e-9:
        raise ValueError("large linear solve residual")


def load(folder=HERE, *, design_mm=None):
    expected = (
        EXPECTED if design_mm is None else {"design": (-0.075 + 0.001 * design_mm, 0.025, 0.155)}
    )
    cases = {k: {} for k in expected}
    for label in ("fine", "metal", "sample"):
        file = folder / (("" if design_mm is None else "design-") + label + ".csv")
        with file.open(newline="") as f:
            for row in csv.DictReader(f):
                key, tag = row["case"], row["refinement"]
                if tag in cases[key] or not (tag == label or (label == "fine" and tag == "voxel")):
                    raise ValueError(f"unexpected refinement record in {file}")
                validate(row)
                for name, val in zip(("x_m", "y_m", "z_m"), expected[key], strict=True):
                    if abs(float(row[name]) - val) > 1e-12:
                        raise ValueError(f"wrong {name} for {key}")
                if float(row["eps_re"]) != 2 or float(row["eps_im"]) != (
                    -0.2 if design_mm is None else 0
                ):
                    raise ValueError(f"wrong material for {key}")
                cases[key][tag] = row
    for name, rows in cases.items():
        if set(rows) != {"fine", "metal", "voxel", "sample"}:
            raise ValueError(f"missing controls for {name}")
    return cases


def check(cases):
    for name, data in cases.items():
        fine = data["fine"]
        refinements = {k: r for k, r in data.items() if k != "fine"}
        if name == "design":
            x = number(fine, "dZ").imag
            step = max(abs(number(r, "dZ").imag - x) for r in refinements.values())
            print(f"Design ΔX {x:.5f} Ω, largest refinement change {step:.5f} Ω")
            if step > 0.02:
                raise AssertionError("design reference unresolved")
            if abs(x - 4.50) > 0.05:
                raise AssertionError("design outside the target")
        else:
            errors = {k: compare(r, fine) for k, r in refinements.items()}
            for label, (_, _, limit) in METRICS.items():
                largest, cause = max((r[label], k) for k, r in errors.items())
                print(f"{name} {label} moved by at most {largest:.4f}% on {cause}")
                if largest >= limit / 2:
                    raise AssertionError(f"{name} {label} unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    parser.add_argument("--design-mm", type=float)
    args = parser.parse_args()
    check(load(args.folder, design_mm=args.design_mm))
