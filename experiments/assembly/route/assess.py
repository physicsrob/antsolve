"""Compare the installed elbow to matching rows of the earlier swept-metal study."""

import argparse
import csv
from math import hypot, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "bends/evidence"
CASES = ((1, 2), (2, 0), (2, 1), (2, 2), (4, 2))
FIELDS = ("theta90", "phi90", "theta45", "phi45")
CURRENTS = ("mean", "inner", "outer")


def _key(row):
    return int(row["level"]), int(row["m"])


def _read(filename):
    with filename.open(newline="") as src:
        return list(csv.DictReader(src))


def _archived(name):
    return {
        _key(row): row
        for row in _read(ARCHIVE / name)
        if (row["case"], row["study"], row["radius_mm"], row["degree"], row["order"])
        == ("bend", "base", "10", "2", "8")
    }


def _complex(row, name, unit):
    return complex(float(row[f"{name}_real_{unit}"]), float(row[f"{name}_imag_{unit}"]))


def _relative(values, reference):
    return hypot(*(abs(v - r) for v, r in zip(values, reference, strict=True))) / hypot(
        *(abs(r) for r in reference)
    )


def compare(rows):
    surfaces, cuts = _archived("surface.csv"), _archived("turns.csv")
    for row in rows:
        key = _key(row)
        first, cut = surfaces[key], cuts[key]
        if not all(isfinite(float(v)) for v in row.values()):
            raise ValueError(f"nonfinite data at {key}")
        if int(row["unknowns"]) != int(first["unknowns"]):
            raise ValueError(f"check the current space at {key}")
        z = complex(float(row["r_ohm"]), float(row["x_ohm"]))
        z0 = complex(float(first["r_ohm"]), float(first["x_ohm"]))
        far = [_complex(row, name, "v") for name in FIELDS]
        old = [_complex(first, name, "v") for name in FIELDS]
        current = [_complex(row, name, "a") for name in CURRENTS]
        expected = [_complex(cut, name, "a") for name in CURRENTS]
        forward = far[0] + 0.6j * far[1]
        receive = _complex(row, "receive", "v")
        feed = (0.5 / z).real
        diff = {
            "Z_rel": abs(z / z0 - 1),
            "field_rel": _relative(far, old),
            "cut_rel": _relative(current, expected),
            "power_rel": abs(float(row["radiated_w"]) / feed - 1),
            "receive_rel": abs(receive / forward - 1),
            "null_V": abs(far[-1]),
        }
        if not (
            feed > 0
            and abs(float(row["accepted_w"]) / feed - 1) < 1e-10
            and float(row["residual"]) < 1e-7
            and max(diff.values()) < 1e-5
            and diff["receive_rel"] < 1e-8
            and diff["null_V"] < 1e-8
        ):
            raise AssertionError(f"check the elbow at {key}: {diff}")
        yield dict(level=key[0], m=key[1], ratio=abs(current[1] / current[2]), **diff)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path, default=HERE / "elbow.csv")
    rows = _read(parser.parse_args().table)
    if tuple(map(_key, rows)) != CASES:
        raise ValueError("expected the five axial and angular checks in order")
    for result in compare(rows):
        print(" ".join(f"{k}={v:.6g}" for k, v in result.items()))


if __name__ == "__main__":
    main()
