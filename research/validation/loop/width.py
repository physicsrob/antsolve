"""Width above a fixed 10 mS conductance on both sides of the HiK resonance."""

import argparse
import csv
from pathlib import Path
import sys

from .read import read

HERE = Path(__file__).resolve().parent
TARGET = 10.0


def observations():
    return read("flanks.csv")["high"]["G"]


def predictions():
    points = []
    for name in ("solves.csv", "side_samples.csv"):
        with (HERE / name).open() as f:
            for row in csv.DictReader(f):
                if row["load"] == "high" and row.get("mesh", "fine") == "fine":
                    points.append(
                        (float(row["perimeter_over_wavelength"]), float(row["G_mS"]))
                    )
    return sorted(points)


def brackets(points):
    intervals = [
        (a, b)
        for a, b in zip(points, points[1:])
        if (a[1] - TARGET) * (b[1] - TARGET) < 0
    ]
    if (
        len(intervals) != 2
        or intervals[0][0][1] >= TARGET
        or intervals[1][1][1] >= TARGET
    ):
        raise ValueError("expected a rising and a falling crossing")
    return intervals


def intercept(a, b):
    return a[0] + (TARGET - a[1]) * (b[0] - a[0]) / (b[1] - a[1])


def refine():
    import torch

    from .model import admittance
    from .sweep import MESHES

    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["side", "perimeter_over_wavelength", "G_mS", "B_mS"])
    for side, (a, b) in zip(("left", "right"), brackets(predictions()), strict=True):
        for _ in range(6):
            x = intercept(a, b)
            if not a[0] < x < b[0]:
                raise ArithmeticError("interpolated point left bracket")
            y = admittance(x, "high", *MESHES["fine"])
            writer.writerow([side, x, y.real, y.imag])
            sys.stdout.flush()
            if abs(y.real - TARGET) < 0.05:
                break
            if (a[1] - TARGET) * (y.real - TARGET) < 0:
                b = (x, y.real)
            else:
                a = (x, y.real)
        else:
            raise ArithmeticError("unresolved conductance crossing")


def report():
    left, right = [intercept(a, b) for a, b in brackets(observations())]
    print(f"measured dots {left:.5f} to {right:.5f}, width {right - left:.5f}")
    last = {}
    with (HERE / "width.csv").open() as src:
        for row in csv.DictReader(src):
            last[row["side"]] = (
                float(row["perimeter_over_wavelength"]),
                float(row["G_mS"]),
            )
    if max(abs(y - TARGET) for _, y in last.values()) >= 0.05:
        raise ValueError("check crossing estimates")
    lo, hi = last["left"][0], last["right"][0]
    print(f"model {lo:.5f} to {hi:.5f}, width {hi - lo:.5f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", action="store_true")
    if parser.parse_args().solve:
        refine()
    else:
        report()
