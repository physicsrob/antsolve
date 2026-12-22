"""Replay the Angelakos end-load impedance scores with Python alone."""

from argparse import ArgumentParser
import csv
from math import isfinite, pi, sqrt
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


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=HERE / "angelakos.csv")
    report(parser.parse_args().predictions)
