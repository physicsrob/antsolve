"""Locate the descending susceptance zeros of the image-loop models.

Use the same drive and perimeter at every mesh. Solve the full system at
each trial point. No measurement coordinates are read by this module.
"""

import argparse
import csv
import math
import sys

import torch

from .model import EPSILON, SPAN, admittance

BRACKETS = {"empty": (1.085, 1.112), "ptfe": (1.057, 1.087), "high": (0.982, 1.008)}
MESHES = {"coarse": (1, 2), "medium": (2, 3), "fine": (2, 4)}


def solve(load, mesh, span, write):
    metal, level = MESHES[mesh]

    def evaluate(x):
        y = admittance(x, load, metal, level, span)
        if not (math.isfinite(y.real) and math.isfinite(y.imag) and y.real > 0):
            raise ArithmeticError("nonfinite or active admittance")
        write([load, mesh, span * 1000, x, y.real, y.imag])
        return (1000 / y).imag

    lo, hi = BRACKETS[load]
    a, b = evaluate(lo), evaluate(hi)
    if not (a < 0 < b):
        raise ValueError("reactance did not bracket a rising crossing")
    # Local secant step on reactance, which is smoother here than susceptance.
    # Save the evaluated proposal too, so a failed interpolation is visible.
    for _ in range(5):
        slope = (b - a) / (hi - lo)
        x = lo - a / slope
        if not min(lo, hi) < x < max(lo, hi):
            raise ValueError("interpolant left its bracket")
        value = evaluate(x)
        if abs(value / slope) < 0.0001:
            return
        if value < 0:
            lo, a = x, value
        else:
            hi, b = x, value
    raise ValueError("reactance crossing is unresolved")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", choices=MESHES)
    parser.add_argument("--load", choices=EPSILON)
    parser.add_argument("--span-mm", type=float, default=1000 * SPAN)
    args = parser.parse_args()
    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["load", "mesh", "span_mm", "perimeter_over_wavelength", "G_mS", "B_mS"]
    )

    def save(values):
        writer.writerow(values)
        sys.stdout.flush()

    for load in [args.load] if args.load else EPSILON:
        solve(load, args.mesh, args.span_mm / 1000, save)


if __name__ == "__main__":
    main()
