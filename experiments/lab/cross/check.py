"""Replay frozen transverse checks, optionally with an independent candidate CSV."""

import argparse
import cmath
import csv
import math
from pathlib import Path

HERE = Path(__file__).parent
CASES = ("bare", "equal", "one", "unequal", "far", "close")
LIMITS = dict(C=1e-4, G=1e-3, Z0=1e-4, gamma=1e-4, H1=1e-3, H2=1e-3, dD=1e-3, deps1=1e-3)
ZEROS = dict(G=1e-13, H1=2e-13, H2=2e-13, deps1=1e-21)
COMPLEX = ("C", "Z0", "gamma", "dD", "deps1")
DIAGNOSTICS = ("Wair", "W1", "W2", "free", "charge_error", "residual")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def records(raw, *, candidate=False):
    table = {}
    for row in raw:
        case = row["case"]
        require(case not in table, f"duplicate {case}")
        record = {}
        for key in LIMITS:
            if key in COMPLEX:
                re = row.get(key + "_re", "")
                im = row.get(key + "_im", "")
                if candidate and case != "unequal" and key in ("deps1", "dD") and not (re or im):
                    continue
                value = complex(float(re), float(im))
            else:
                value = float(row[key])
            require(cmath.isfinite(value), f"nonfinite {case} {key}")
            record[key] = value
        if not candidate:
            record.update((key, float(row[key])) for key in DIAGNOSTICS)
            closure(case, record)
        table[case] = record
    require(set(table) == set(CASES), f"expected {CASES}, found {tuple(table)}")
    return table


def closure(case, row):
    for key in DIAGNOSTICS:
        require(math.isfinite(row[key]) and row[key] >= 0, f"{case} invalid {key}")
    for key in ("charge_error", "residual"):
        require(row[key] <= 1e-8, f"{case} {key}")
    for key in ZEROS:
        zero = {
            "G": ("bare", "equal"),
            "H1": ("bare", "equal"),
            "H2": ("bare", "equal", "one"),
            "deps1": ("bare",),
        }
        if case in zero[key]:
            require(abs(row[key]) <= ZEROS[key], f"{case} expected zero {key}")
        else:
            require(row[key].real > 0, f"{case} expected positive {key}")
    require(row["C"].real > 0, f"{case} nonpositive capacitance")
    power = -4 * math.pi * 10e6 * row["C"].imag
    electric = row["Wair"] + row["W1"] + row["W2"]
    require(math.isclose(row["C"].real, electric, rel_tol=1e-8), f"{case} field energy")
    zero_allowance = 2e-13 if case in ("bare", "equal") else 0
    for estimate in (2 * row["G"], row["H1"] + row["H2"]):
        require(math.isclose(power, estimate, rel_tol=1e-8, abs_tol=zero_allowance), f"{case} heat")


def compare(reference, trial, *, factor=1.0, details=False):
    """Relative errors for nonzeros, absolute SI errors for exact zeros."""
    maxima = dict.fromkeys(LIMITS, 0.0)
    if details:
        print("case     " + "".join(f"{key:>10}" for key in LIMITS))
    for case in CASES:
        fields = []
        for key, tolerance in LIMITS.items():
            if key not in trial[case]:
                fields.append("   missing")
                continue
            target = reference[case][key]
            error = abs(trial[case][key] - target)
            if target:
                error /= abs(target)
                maxima[key] = max(maxima[key], error)
            else:
                tolerance = ZEROS[key]
            fields.append(f"{error:10.2g}")
            require(
                error <= factor * tolerance,
                f"{case} {key} {error:.4g} exceeds {factor * tolerance:.4g}",
            )
        if details:
            print(f"{case:<9}" + "".join(fields))
    return maxima


def replay(directory=HERE):
    ref = records(rows(directory / "results.csv"))
    old = rows(directory / "refinement.csv")
    require({r["grid"] for r in old} == {"coarse", "medium"}, "unexpected grid")
    coarse, medium = (records(r for r in old if r["grid"] == name) for name in ("coarse", "medium"))
    for case in CASES:
        require(coarse[case]["free"] < medium[case]["free"] < ref[case]["free"], case)
    maxima = compare(ref, medium, factor=0.1)
    print("Maximum relative changes from medium to fine over nonzero values")
    print("  ".join(f"{name} {value:.3g}" for name, value in maxima.items()))
    controls = rows(directory / "controls.csv")
    names = {item["control"] for item in controls}
    require(len(names) == len(controls) == 17, "expected 17 distinct controls")
    for item in controls:
        expected = complex(float(item["expected_re"]), float(item["expected_im"]))
        actual = complex(float(item["actual_re"]), float(item["actual_im"]))
        error = abs((actual - expected) / expected)
        require(error <= float(item["tolerance"]), f"{item['control']} {error}")
    print(f"{len(controls)} additional checks passed")
    return ref


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path, nargs="?")
    parser.add_argument("--directory", type=Path, default=HERE)
    args = parser.parse_args()
    ref = replay(args.directory)
    if args.candidate:
        trial = records(rows(args.candidate), candidate=True)
        print("Candidate differences (relative, absolute SI at zero)")
        compare(ref, trial, details=True)


if __name__ == "__main__":
    main()
