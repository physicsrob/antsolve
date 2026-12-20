"""Small, portable, inspectable results. Keep the two parts of complex data."""

import csv
from pathlib import Path


HERE = Path(__file__).parent


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def complex_columns(**values):
    return {
        key + end: getattr(z, part)
        for key, z in values.items()
        for end, part in [("_re", "real"), ("_im", "imag")]
    }


def number(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def save(filename, rows):
    with (HERE / filename).open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
