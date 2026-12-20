"""Portable evidence for the independent calculations."""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ETA = 376.73


def read(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def columns(**phasors):
    return {
        key + suffix: getattr(z, attr)
        for key, z in phasors.items()
        for attr, suffix in (("real", "_re"), ("imag", "_im"))
    }


def number(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))
