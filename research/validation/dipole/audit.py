"""Check the relationship between the three panels of Fig. 7.31.

The solid simulations serve only as a scale check. They never enter measured.csv.
"""

from argparse import ArgumentParser
from pathlib import Path
import re
from statistics import median

from .extract import at, curves, paths


def solid(pdf):
    # Unlike the four dashed curves, PDF paths for the solid FDTD series
    # can join the end of one trace and the start of the next. Split these
    # at a restart on the left side of the frame.
    data = []
    for item in paths(pdf, 191):
        if item.get("stroke-width") == "0.111":
            pts = re.findall(r"(?:M|L) ([\d.]+) ([\d.]+)", item.get("d", ""))
            frame = [tuple(map(float, p)) for p in pts]
            (x0, y0), (x1, y1) = min(frame), max(frame)
        if item.get("stroke-width") != "0.888" or item.get("stroke-dasharray"):
            continue
        for xs, ys in re.findall(r"(?:M|L) ([\d.]+) ([\d.]+)", item.get("d", "")):
            x, y = float(xs), float(ys)
            if x == x0:
                data.append([])
            j = len(data) - 1
            mhz = 500 + (x - x0) * 3500 / (x1 - x0)
            value = (-1000, -1000, 0, 0)[j] + (y - y0) * (2500, 2500, 2, 4)[j] / (
                y1 - y0
            )
            if data[j] and mhz == data[j][-1][0]:
                continue
            data[j].append((mhz, value))
    if len(data) != 4 or any(sorted(p) != p for p in data):
        raise ValueError("check solid paths on page 191")
    return data


def closure(data, z0):
    errors = {}
    for f in range(500, 3751, 50):
        r, x, gr, gain = (at(curve, f) for curve in data)
        errors[f] = abs(gr - gain * 4 * z0 * r / ((z0 + r) ** 2 + x * x))
    worst = max(errors, key=errors.get)
    return f"median {median(errors.values()):.5f}, maximum {errors[worst]:.5f} at {worst} MHz"


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    src = cli.parse_args().pdf
    first, second = curves(src, 191), curves(src, 193)
    for name, a, b in zip(("R", "X", "Gr", "G"), first, second, strict=True):
        print(
            name,
            "repeat figure max",
            max(abs(at(a, f) - at(b, f)) for f in range(500, 3751, 50)),
        )
    for name, data in (("dashed measurements", first), ("solid FDTD", solid(src))):
        for impedance in (50, 100):
            print(name, impedance, closure(data, impedance))
