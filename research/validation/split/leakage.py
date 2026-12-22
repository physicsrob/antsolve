"""Run the lossless split cube with explicit interior currents.

For a closed body the interior equivalent sources should radiate no field
in the unphysical continuation of that material outside the body. Measure
that field separately, before eliminating any edge coefficients.
"""

import argparse
from contextlib import nullcontext
import csv
import sys
from unittest.mock import patch

import numpy as np
import torch

from experiments.physics.volume import wave
from antsolve.solvers.joint import composite, fields, integrals
from antsolve.solvers.joint.types import Currents

from .scatter import ETA, K, MATERIALS, SIDE, X, Y, Z


def regions(body):
    """Use all electric coefficients first, then all magnetic coefficients."""
    for part, indices, epsilon in [(body, np.arange(body.n), 1.0)] + [
        (part, indices, eps.real)
        for (part, indices), eps in zip(body.parts, MATERIALS, strict=True)
    ]:
        yield part, np.concatenate([indices, indices + body.edges]), epsilon


def outgoing(part, index, u, order):
    # For real index m, eta = ETA/m. fields.far uses M/ETA as input,
    # so rescale its magnetic column and convert E back to the local eta.
    j, m = np.split(u, 2)
    local = Currents(
        part, torch.zeros(3, dtype=torch.float64), torch.from_numpy(j), torch.from_numpy(index * m)
    )
    directions, weights = wave.sphere_rule(order)
    e = fields.far((local,), K * index, directions).numpy() / index
    return weights @ (abs(e) ** 2).sum(-1) / (2 * ETA / index)


def control(n):
    obj = composite.LayeredBox((0, 0, 0), (SIDE,) * 3, (n,) * 3, axis=0, interfaces=(0,))
    body = composite.snapshot(obj)
    matrix = np.zeros((2 * body.edges, 2 * body.edges), dtype=complex)
    rhs = np.zeros((2 * body.edges, 2), dtype=complex)
    for part, indices, eps in regions(body):
        matrix[np.ix_(indices, indices)] += composite._medium(part, K, eps, order=10)
        if part is body:
            zero = torch.zeros(3, dtype=torch.float64)
            for col, pol in enumerate((X, Y)):
                rhs[indices, col] = fields.incident(body, K, zero, -Z, pol, dielectric=True).numpy()
    solved = np.linalg.solve(matrix, rhs)
    for name, drive, u in zip("xy", rhs.T, solved.T, strict=True):
        row = dict(
            side_cells=n,
            polarization=name,
            residual=np.linalg.norm(matrix @ u - drive) / np.linalg.norm(drive),
            extinction_W=0.5 * np.vdot(drive, u).real,
        )
        for medium, (part, idx, eps) in zip(("vacuum", "low", "high"), regions(body), strict=True):
            for order in (10, 14):
                row[f"{medium}{order}_W"] = outgoing(part, np.sqrt(eps), u[idx], order)
        yield row


def gauss_rule(degree):
    """Isolate the smooth matrix quadrature on the two-cell control."""
    if degree != 6:
        raise ValueError("unexpected production quadrature")
    x, w = np.polynomial.legendre.leggauss(9)
    a, b = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    weights = np.outer(w, w) * (1 - a) / 2
    return np.stack((a, (1 - a) * b, (1 - a) * (1 - b), weights), axis=-1).reshape(-1, 4)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("levels", nargs="+", type=int, choices=(2, 4, 6, 8))
    cli.add_argument("--gauss", action="store_true", help="refine the smooth matrix rule at n=2")
    args = cli.parse_args()
    if args.gauss and args.levels != [2]:
        cli.error("the rule control uses only the coarsest mesh")
    # Replace only the rule in this standalone process. Excitation and
    # far fields retain the same independent integration as before.
    with patch.object(integrals, "smooth_rule", gauss_rule) if args.gauss else nullcontext():
        write(args.levels)


def write(levels):
    stream = None
    for n in levels:
        for row in control(n):
            if stream is None:
                stream = csv.DictWriter(sys.stdout, list(row), lineterminator="\n")
                stream.writeheader()
            stream.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
