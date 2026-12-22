"""Exploratory clearance test. Requires Torch and the C++17 surface kernel."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from antsolve.solvers.joint import coupling
from antsolve.solvers.joint.types import Surface

from .panels import K, PANELS, spatial, weak


def mirror(panel, order):
    """Place the negative transported current on the mirror of a horizontal square."""
    o, a, b = panel
    vertices = np.stack((o, o + a, o + a + b, o + b))
    triangles = np.array([[0, 1, 2], [0, 2, 3]], np.int64)
    labels = np.array([[0, 1, 0], [0, 0, -1]], np.int32)
    target = Surface(vertices, triangles, labels)
    source = Surface(vertices * [1, 1, -1], triangles, -labels)
    args = (target, source, K, (0.0, 0.0, 0.0))
    value = coupling.mutual(*args, order=order)
    slope = coupling.mutual(*args, order=order, derivative=True)
    return np.array([value[0, 0], 2 * slope[2, 0, 0]])


def results():
    for height in (12, 6, 3):
        panels = PANELS[:1].copy()
        panels[0, 0, 2] = 0.001 * height
        values = {
            "point6": spatial(None, 6, 14, 32, panels=panels)[:, 0, 0],
            "weak6": weak(6, panels=panels)[1][:, 0, 0],
            "weak14": weak(14, panels=panels)[1][:, 0, 0],
            "weak18": weak(18, panels=panels)[1][:, 0, 0],
            "joint6": mirror(panels[0], 6),
            "joint10": mirror(panels[0], 10),
        }
        for method, pair in values.items():
            yield height, method, *pair


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the clearance CSV")
    args = parser.parse_args()
    rows = list(results())
    if args.write:
        with Path(__file__).with_name("clearance.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["height_mm", "method", "reflected", "slope"])
            writer.writerows(rows)
    for row in rows:
        print(*row)
