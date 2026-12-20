"""One frequency, locally graded cube and six polynomial wire coefficients."""

import argparse
import csv
import sys

import numpy as np

from ..ilic.wire import point_matrix
from .model import Problem, WIRE, DEGREE
from .surface import mesh
from .radiation import power

CASES = {
    "coarse": (1, (2, 3, 2), {}),
    "start": (2, (3, 4, 3), {}),
    "middle": (2, (4, 6, 5), {}),
    "refined": (2, (5, 8, 7), {}),
    "integration": (2, (4, 6, 5), dict(order=14, interval_rule=40, around=16, bend=0.94)),
    "uniform": (4, (2, 1, 1), {}),
    "uniform-finer": (4, (4, 2, 2), {}),
    "local": (4, (4, 2, 2), {}),
    "uniform-check": (4, (2, 1, 1), dict(order=15, interval_rule=48, around=16, bend=0.94)),
    "uniform-x": (4, (4, 1, 1), {}),
    "uniform-y": (4, (2, 2, 1), {}),
    "uniform-z": (4, (2, 1, 2), {}),
    "local-y": (4, (2, 2, 1), {}),
    "local-y4": (4, (2, 4, 1), {}),
    "local-y4-z2": (4, (2, 4, 2), {}),
    "degree": (3, (4, 6, 4), {}),
    "degree-finer": (3, (5, 7, 5), {}),
}


def problem(label):
    p, counts, opts = CASES[label]
    grid = mesh(*counts)
    if label.startswith("uniform"):
        grid = tuple(np.linspace(x[0], x[-1], len(x)) for x in grid)
    if label.startswith("local-y"):
        grid = (np.linspace(0.01, 1.01, 3), *grid[1:])
    return Problem(grid, p, **opts)


def sample(label, w):
    p, counts, _ = CASES[label]
    a = problem(label)
    d = a.medium(1.0)
    for eps in (1.0, 2.0):
        r = a.solve(d, w, eps)
        z, dy = r["z"], r["dy"]
        accepted = (0.5 / z).real
        out = power(a, r)
        yield dict(
            case=label,
            p=p,
            nx=counts[0],
            ny=counts[1],
            nz=counts[2],
            n=r["n"],
            eps=eps,
            r=z.real,
            x=z.imag,
            dg_us=dy.real,
            db_us=dy.imag,
            accepted_mw=1000 * accepted,
            radiated_mw=1000 * out,
            power_relative=abs(out / accepted - 1),
            reciprocity=r["reciprocity"],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cases", nargs="*", default=list(CASES))
    args = cli.parse_args()
    w = point_matrix(WIRE, DEGREE, 32768)
    writer = None
    for label in args.cases:
        for row in sample(label, w):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, row, lineterminator="\n")
                writer.writeheader()
            writer.writerow({k: f"{v:.11g}" if isinstance(v, float) else v for k, v in row.items()})
            sys.stdout.flush()
