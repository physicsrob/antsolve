"""Reduce paired wall measurements at a single frequency. See README.md."""

import argparse
import csv
from math import isfinite

HEADER = ["mount", "stock", "wall", "R_ohm", "X_ohm", "u_ohm"]


def difference(left, right):
    """Subtract complex readings and add worst-case error radii."""
    return left[0] - right[0], left[1] + right[1]


def mounts(stream):
    rows = csv.reader(stream)
    if next(rows, None) != HEADER:
        raise ValueError(f"expected {','.join(HEADER)}")
    for mount, stock in enumerate("BJJBBJJB", 1):
        readings = []
        for wall in "0110":
            row = next(rows, [])
            if len(row) != 6 or row[:3] != [str(mount), stock, wall]:
                raise ValueError(f"expected mount {mount}, stock {stock}, wall {wall}")
            r, x, u = map(float, row[3:])
            if not all(map(isfinite, (r, x, u))) or u < 0:
                raise ValueError(f"invalid reading on row {rows.line_num}")
            readings.append((complex(r, x), u))

        def mean(i, j):
            a, b = readings[i], readings[j]
            return (a[0] + b[0]) / 2, (a[1] + b[1]) / 2

        off = mean(0, 3)
        yield stock, (off, difference(mean(1, 2), off))
    if next(rows, None) is not None:
        raise ValueError("unexpected data after mount 8")


def contrasts(stream):
    paired = list(mounts(stream))
    results = {"K": [], "W_B": [], "W_J": [], "D": []}
    for i in range(0, len(paired), 2):
        pair = dict(paired[i : i + 2])
        b, wb = pair["B"]
        j, wj = pair["J"]
        results["K"].append(difference(j, b))
        results["W_B"].append(wb)
        results["W_J"].append(wj)
        results["D"].append(difference(wj, wb))
    for name, values in results.items():
        center = sum(z for z, _ in values) / len(values)
        radius = max(abs(z - center) + u for z, u in values)
        if not isfinite(radius):
            raise ValueError("nonfinite contrast")
        yield name, center, radius


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("csv", type=argparse.FileType("r"))
    for name, center, radius in contrasts(cli.parse_args().csv):
        print(f"{name:3} {center:+.9g} ohm   reading and repeat radius {radius:.6g} ohm")
