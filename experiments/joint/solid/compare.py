"""Read the sphere measurements and recompute the comparisons without a numerical solver."""

import csv
from math import isfinite
from pathlib import Path

SAVED = Path(__file__).with_name("sphere.csv")
CASES = {
    "dipole": ("radial", "tangent", "tilted_radial", "tilted_tangent"),
    "transfer": ("transfer_0_2", "transfer_0_3", "transfer_1_2", "transfer_1_3"),
    "plane": ("forward", "back"),
}


def number(row, name):
    v = complex(float(row[name + "_re"]), float(row[name + "_im"]))
    if not isfinite(abs(v)):
        raise ValueError(f"nonfinite {name} for {row['case']}")
    return v


def summarize(rows):
    index = {}
    for row in rows:
        key = (
            int(row["level"]),
            int(row["match"]),
            complex(float(row["eps"]), -float(row["loss"])),
            row["case"],
        )
        if key in index:
            raise ValueError(f"duplicate sphere result {key}")
        index[key] = row
    if len(index) != 100:
        raise ValueError("expected 100 distinct sphere results")
    for level in (2, 3, 4):
        print("level", level)
        for case, probes in CASES.items():
            group = [index[level, 1, eps, p] for p in probes for eps in (1, 2, 4 - 0.2j)]
            for key, ref in (
                ("value", "mie"),
                ("slope", "mie_slope"),
                ("distance", "mie_distance"),
            ):
                if key == "distance" and case != "dipole":
                    continue
                errors, zero = [], []
                for r in group:
                    candidate, target = number(r, key), number(r, ref)
                    if abs(target) <= 1e-8:
                        zero.append(abs(candidate - target))
                    else:
                        errors.append(abs(candidate / target - 1))
                print(
                    f"{case:8} {key:8} max relative {100 * max(errors):.4f}%",
                    f"max absolute near zero {max(zero):.4g}" if zero else "",
                )

    for case in ("radial", "forward"):
        old, new = (index[4, m, 2, case] for m in (0, 1))
        ref = number(new, "mie")
        before, after = (100 * abs(number(r, "value") / ref - 1) for r in (old, new))
        print(f"{case:8} inscribed {before:.5f}%   equal volume {after:.5f}%")


if __name__ == "__main__":
    with SAVED.open(newline="") as f:
        summarize(csv.DictReader(f))
