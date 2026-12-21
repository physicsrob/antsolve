"""Replay the radiation comparisons from CSV with only the standard library."""

import csv
from math import isfinite
from pathlib import Path

CASES = ("span", "flush", "lossy", "gap", "collar")
ANGLES = (0.0, 0.4, 0.8)


def table(name, cases, angles=True):
    rows = {}
    with Path(__file__).with_name(name + ".csv").open(newline="") as file:
        for record in csv.DictReader(file):
            case = record.pop("case")
            key = (case, float(record.pop("mu"))) if angles else case
            values = {k: float(v) for k, v in record.items()}
            if key in rows or not all(isfinite(v) for v in values.values()):
                raise ValueError(f"invalid record {key} in {name}")
            rows[key] = values
    wanted = {(case, angle) for case in cases for angle in ANGLES} if angles else set(cases)
    if rows.keys() != wanted:
        raise ValueError(f"missing or unexpected cases in {name}")
    return rows


def component(data, label):
    return complex(data[label + "_re"], data[label + "_im"])


def relative(value, reference):
    return abs(value - reference) / abs(reference)


def delta(fields, mu):
    return fields["collar", mu] - fields["gap", mu]


def compare(level, reference):
    fields = table(f"field{level}", CASES)
    powers = table(f"power{level}", CASES, angles=False)
    if any(not (row["input"] > row["heat"] >= 0 and row["p16"] > 0) for row in powers.values()):
        raise ValueError("invalid meridian power")
    far = {key: component(row, "far") for key, row in fields.items()}
    current = {
        key: sum(component(row, label) for label in ("pec", "feed", "bound"))
        for key, row in fields.items()
    }

    air = table("matched", ("1", "2", "3"))
    matched = max(
        relative(far["collar", m] - component(air[str(level), m], "far"), delta(reference, m))
        for m in ANGLES
    )
    print(f"Air on the same collar grid at level {level} gives error {matched:.6g} in the change")
    errors = dict(
        current=max(relative(far[key], total) for key, total in current.items()),
        spectral=max(relative(far["span", m], reference["span", m]) for m in ANGLES),
        surface=max(
            relative(far[key], reference[key]) for key in far if key[0] in ("gap", "collar")
        ),
        collar_change=max(relative(delta(far, m), delta(reference, m)) for m in ANGLES),
        balance=max(relative(row["p16"], row["input"] - row["heat"]) for row in powers.values()),
        cylinder=max(
            relative(row["p16"], row[f"cylinder_{i}"])
            for row in powers.values()
            for i in (32, 53, 71)
        ),
        angular=max(relative(row["p16"], row["p32"]) for row in powers.values()),
    )
    if level == 3:
        for name, label in (("gap", "feed"), ("lossy", "bound")):
            change = max(
                abs(component(row, label) / current[key])
                for key, row in fields.items()
                if key[0] == name
            )
            print(f"Omitting {label} on {name} changes the current transform by {change:.8g}")
    return errors


def main():
    data = table("references", ("span", "span_96", "gap", "collar"))
    reference = {key: complex(row["real_V"], row["imag_V"]) for key, row in data.items()}
    nested = max(relative(reference["span_96", m], reference["span", m]) for m in ANGLES)
    print(f"Changing from 96 to 192 spectral modes changes F by {nested:.8g}")
    fine = {
        key: complex(row["real_V"], row["imag_V"])
        for key, row in table("fine", ("gap", "collar")).items()
    }
    surface_shift = max(relative(reference[key], value) for key, value in fine.items())
    delta_shift = max(relative(delta(reference, m), delta(fine, m)) for m in ANGLES)
    print(
        f"Refining the independent surfaces changes F by {surface_shift:.8g} and the collar signal by {delta_shift:.8g}"
    )
    ref_signal = delta(reference, 0.0)
    print(
        f"Broadside collar change in microvolts {1e6 * ref_signal:.8g} with magnitude {1e6 * abs(ref_signal):.8g}"
    )
    print("Maximum relative discrepancies")
    for level in (1, 2, 3):
        errors = compare(level, reference)
        print(level, *(f"{k}={v:.6g}" for k, v in errors.items()))

    slopes = table("slopes", ("air", "lossy", "collar"))
    errors["slope_F"] = max(
        relative(component(r, "ad"), component(r, "fd")) for r in slopes.values()
    )
    errors["slope_P"] = max(relative(r["ad_W"], r["fd_W"]) for r in slopes.values())
    print(
        f"Relative material derivative errors in F and P {errors['slope_F']:.6g} {errors['slope_P']:.6g}"
    )
    targets = dict(
        current=5e-4,
        spectral=1e-3,
        surface=1e-3,
        collar_change=0.02,
        balance=5e-4,
        cylinder=2e-3,
        angular=1e-6,
        slope_F=1e-3,
        slope_P=1e-3,
    )
    failures = [key for key, target in targets.items() if not errors[key] < target]
    if failures:
        raise SystemExit("Outside proposed scales for " + ", ".join(failures))


if __name__ == "__main__":
    main()
