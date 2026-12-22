"""Replay the Angelakos end-load impedance scores with Python alone."""

from argparse import ArgumentParser
import csv
from cmath import exp, phase
from math import acos, isfinite, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZC = 215.4
LENGTHS = (2.2, 2.6, 3.0, pi, 3.3, 3.5, 3.8, 4.0)


def records(path):
    with path.open() as file:
        for data in csv.DictReader(file):
            name = data.pop("trial", None)
            x = float(data.pop("kh"))
            row = {key: float(value) for key, value in data.items()}
            if not all(isfinite(value) for value in row.values()):
                raise ValueError("nonfinite image-line record")
            yield x, name, row


def gamma(row):
    z = complex(row["r_ohm"], row["x_ohm"])
    return (z - ZC) / (z + ZC)


def currents(calculations):
    print("kh  arm/line  reading envelope  predicted")
    picks = list(records(HERE / "peaks.csv"))
    if tuple(x for x, _, _ in picks) != (2.2, pi, 3.5, 4.0):
        raise ValueError("unexpected peak lengths")
    for x, _, row in picks:
        origin = row["baseline_y"]
        a = origin - row["arm_y"]
        f, g = sorted([origin - row[key] for key in ("first_y", "second_y")], reverse=True)
        pred = calculations[x, "nominal"]["arm_line_peak"]
        print(
            f"{x:5.3f} {a / f:.4f}  {(a - 5) / (f + 5):.4f} to {(a + 5) / (g - 5):.4f}  {pred:.4f}"
        )


def planes(calculations, observations):
    """Check all possible shifts of the reporting plane, no fitted correction."""
    k = 6.283185308 * 750 / 299.8
    print("kh  magnitude lower bound  allowed shift towards generator in mm, mod half-wave")
    for x, _, measured in observations:
        a, b = gamma(calculations[x, "nominal"]), gamma(measured)
        m, n = abs(a), abs(b)
        bound = abs(m - n)
        if bound > 0.05:
            interval = "none"
        elif m + n <= 0.05:
            interval = "any"
        else:
            half = acos(min(1.0, (m * m + n * n - 0.05**2) / (2 * m * n)))
            center = phase(a / b)
            interval = f"{(center - half) * 500 / k:.3f} to {(center + half) * 500 / k:.3f}"
        print(f"{x:5.3f} {bound:.5f}  {interval}")
    for shift in (-0.00317, 0.00317):
        worst = max(
            abs(gamma(calculations[x, "nominal"]) * exp(-2j * k * shift) - gamma(row))
            for x, _, row in observations
            if x != 2.2
        )
        print("Shift in m and maximum error on reserved rows", shift, worst)


def report(path):
    calculations = {}
    for x, name, rec in records(path):
        if (x, name) in calculations:
            raise ValueError("duplicate record")
        calculations[x, name] = rec
        g = complex(rec["gamma_real"], rec["gamma_imag"])
        if abs(g - gamma(rec)) > 1e-12:
            raise ValueError("inconsistent impedance and reflection")
        if not 0 < rec["accepted_w"] or not 0 <= rec["radiated_w"]:
            raise ValueError("invalid power")
        rec["imbalance"] = abs(rec["radiated_w"] / rec["accepted_w"] - 1)
    expected = {(x, "nominal") for x in LENGTHS}
    expected.update((x, v) for x in (2.2, pi, 4.0) for v in ("angular", "coarse"))
    expected.update((pi, v) for v in ("longer", "tight", "wide"))
    if expected != set(calculations):
        raise ValueError("missing or unexpected image-line record")
    observations = list(records(HERE / "impedances.csv"))
    if tuple(x for x, _, _ in observations) != LENGTHS:
        raise ValueError("unexpected measurement lengths")
    differences = []
    print("kh  measured  predicted  absolute difference in complex reflection")
    for x, _, row in observations:
        pred = calculations[x, "nominal"]
        error = abs(gamma(pred) - gamma(row))
        if x != 2.2:
            differences.append(error)
        print(
            f"{x:5.3f}  {row['r_ohm']:.0f}{row['x_ohm']:+.0f}j",
            f"{pred['r_ohm']:.2f}{pred['x_ohm']:+.2f}j  {error:.5f}",
        )
    print("RMS excluding the open row", sqrt(sum(d**2 for d in differences) / len(differences)))
    print("Maximum and number over 0.05", max(differences), sum(d > 0.05 for d in differences))
    for tag in ("coarse", "angular", "longer", "tight", "wide"):
        changes = [
            abs(gamma(row) - gamma(calculations[x, "nominal"]))
            for (x, name), row in calculations.items()
            if name == tag
        ]
        print("Maximum change", tag, max(changes))
    for key in ("fit", "window", "common", "imbalance", "peak_change"):
        print("Maximum", key, max(row[key] for row in calculations.values()))
    currents(calculations)
    planes(calculations, observations)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=HERE / "angelakos.csv")
    report(parser.parse_args().predictions)
