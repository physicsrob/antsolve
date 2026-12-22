"""Reproduce the placement example with forward AD and a separate static projection."""

from argparse import ArgumentParser
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import solid
from ...joint.prediction import CENTERS, GRIDS, Grid, prepare, save, slopes

assemble = solid.matrix


def projection(surface, k, epsilon, *, order, loop_correction, derivative=False):
    """Find the static error in a second, tiny-k assembly via orthonormal vertex curls."""
    if not loop_correction or derivative:
        raise ValueError("expected the live surface solver with fixed material")
    n = surface.n
    edge = np.zeros((n, len(surface.points)))
    for vertices, labels in zip(surface.triangles, surface.mapping, strict=True):
        for i, j in enumerate(labels):
            if j > 0:
                edge[j - 1, vertices[(i + 1) % 3]] = 1
                edge[j - 1, vertices[(i + 2) % 3]] = -1
    q, r = np.linalg.qr(edge[:, 1:])
    if np.min(np.abs(np.diag(r))) < 1e-8:
        raise ArithmeticError("unexpected dependence between vertex currents")
    # Air above and below has twice the same static contribution. The
    # off-diagonal block is finite in this limit and independent of epsilon.
    static = assemble(surface, 1e-8, 1, order=order)[:n, n:].real
    defect = q @ ((q.T @ static) @ q) @ q.T
    block = assemble(surface, k, epsilon, order=order)
    block[:n, n:] -= defect
    block[n:, :n] += defect
    return block


def bare(surface, k, epsilon, *, order, loop_correction):
    if not loop_correction:
        raise ValueError("unexpected default")
    return assemble(surface, k, epsilon, order=order)


def trial(grid, *, start=0.0, search=True):
    """Run a forward tangent on every iteration. The example uses reverse AD."""
    system = prepare(grid, CENTERS["nominal"])
    air = system.without_solid().solve().impedance
    mm = start
    for _ in range(8):
        value, derivative, _ = slopes(system, (mm * 0.001, 0, 0), 2.0, position=True)
        added = (value[0] - air).imag.item()
        slope = derivative[0].imag.item() * 0.001
        yield dict(mm=mm, dX_ohm=added, slope_ohm_per_mm=slope)
        if not search or abs(4.5 - added) < 0.001:
            return
        mm += (4.5 - added) / slope
    raise ArithmeticError("did not reach the specified target")


def run(folder):
    torch.set_num_threads(1)
    folder.mkdir(parents=True, exist_ok=False)
    for case, method in (("previous", bare), ("projected", projection)):
        with patch.object(solid, "matrix", method):
            rows = list(trial(Grid(1, 8, 12, 4)))
        print(case, rows, flush=True)
        save(folder / (case + ".csv"), rows)
    fine = list(trial(GRIDS["fine"], start=rows[-1]["mm"], search=False))
    print("fine", fine, flush=True)
    save(folder / "fine.csv", fine)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output)
