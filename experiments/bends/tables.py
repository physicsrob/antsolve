"""Shared plain-text evidence format for the surface study."""

import csv
import math
import os
from pathlib import Path

# Run the same evidence tests on an external replay without editing the checkout.
EVIDENCE = Path(os.environ.get("ANTSOLVE_BEND_RESULTS", Path(__file__).with_name("evidence")))


def save(directory, name, rows):
    path = Path(directory) / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)

    def fmt(x):
        if isinstance(x, (str, int)):
            return x
        if not math.isfinite(x):
            raise ValueError(f"non-finite value in {name}")
        return format(x, ".14g")

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            if row.keys() != rows[0].keys():
                raise ValueError(f"inconsistent columns in {name}")
            writer.writerow({k: fmt(v) for k, v in row.items()})


def read(directory, name):
    with (Path(directory) / f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def impedance(row):
    return complex(float(row["r_ohm"]), float(row["x_ohm"]))
