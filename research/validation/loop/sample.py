"""Predict admittance at the abscissa of each measured dot, with the finest mesh."""

import argparse
import csv
import sys

import torch

from .model import EPSILON, admittance
from .read import read
from .sweep import MESHES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--load", choices=EPSILON)
    parser.add_argument("--flanks", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["load", "plot", "perimeter_over_wavelength", "read_mS", "G_mS", "B_mS"]
    )
    observations = read("flanks.csv") if args.flanks else read()
    for name in [args.load] if args.load else EPSILON:
        if name not in observations:
            continue
        mesh = "medium" if name == "empty" else "fine"
        for component, points in observations[name].items():
            for x, reading in points:
                y = admittance(x, name, *MESHES[mesh])
                writer.writerow([name, component, x, reading, y.real, y.imag])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
