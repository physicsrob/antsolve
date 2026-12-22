"""Hold a one-panel quarter turn fixed while varying the inside-rim scale."""

import csv
from pathlib import Path
import sys

import numpy as np

from antsolve.solvers.joint import curved, round


def quarter(ratio, first, order):
    a = 0.001
    path = round.Path((0, 0, 0), (0, 0, 1), first)
    tube = path.arc(ratio * a, (1, 0, 0), 1).tube(a, m=2)
    return curved.matrix(tube, 350.0, order=order)


def rotate():
    # Convert an oblique azimuthal origin to the x axis. The two mean
    # coefficients are unchanged and each charge harmonic rotates by m*phi.
    out = np.eye(6)
    for m in (1, 2):
        alpha = m * np.arctan2(4, 3)
        c, s = np.cos(alpha), np.sin(alpha)
        pair = slice(2 * m - 1, 2 * m + 1)
        out[pair, pair] = [[c, -s], [s, c]]
    return out


def run(path):
    transform = rotate()
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("radius_ratio", "q8_to_q20", "q12_to_q20", "q16_to_q20", "rotate_q12"))
        for ratio in (1.5, 1.1, 1.05, 1.01, 1.005):
            matrices = [quarter(ratio, (3, 4, 0), q) for q in (8, 12, 16, 20)]
            reference = matrices[-1]
            scale = np.sqrt(np.max(abs(reference), axis=1))
            weight = np.outer(scale, scale)
            differences = [np.max(abs(z - reference) / weight) for z in matrices[:-1]]
            aligned = quarter(ratio, (1, 0, 0), 12)
            rotation = np.max(abs(matrices[1] - transform.T @ aligned @ transform) / weight)
            writer.writerow((ratio, *differences, rotation))
    try:
        quarter(1.001, (3, 4, 0), 12)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("expected rejection beyond the angular grid limit")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
