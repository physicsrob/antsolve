"""Scale of a hypothetical, local series impedance on the four square-loop turns."""

from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, ring_current
from research.validation.roundloops.model import COATED, Mesh, square

from .check import A, B, C, K_PER_HZ, LENGTH
from .circle import reference, system

EPS = 2.3
R = 2 * B
# Modeled lossless B zero, then the highest measured frequency.
POINTS = (0.9619744926612716, 1.01678)


def residual(k):
    model = system(R, 4, 12, wave=k)
    z = model.solve().impedance.item()
    dz = model.solve(jacket=Jacket(B, EPS)).impedance.item() - z

    def full(eps):
        value, heat, power = reference(R, A, B, k, eps, modes=18, order=40)
        if abs(heat / power) > 1e-7:
            raise ArithmeticError("heat in a lossless circle")
        return value

    air = full(1)
    np.testing.assert_allclose(air, z, rtol=1e-8)
    return full(EPS) - air, dz


@torch.no_grad()
def measure(x):
    hz = C * x / LENGTH
    target, model = residual(hz * K_PER_HZ)
    mesh = Mesh()
    state = DefaultSolver().solve_surfaces(
        square(COATED, mesh), frequency_hz=hz, jacket=Jacket(B, EPS), order=mesh.order
    )
    body = state.currents[0]
    surface = body.surface
    i = np.flatnonzero(surface.curvature.any(axis=1))
    # Exact for the square of the quadratic current, unconjugated in
    # the reaction. Use |I|² for the triangle inequality separately.
    u, w = np.polynomial.legendre.leggauss(3)
    current = ring_current(body, i[:, None], (1 + u) / 2).numpy() / state.current.item()
    weight = surface.length[i, None] * w / (4 * pi * R)
    np.testing.assert_allclose(weight.sum(), 1, rtol=1e-14)
    moment = np.sum(weight * current**2)
    norm = np.sum(weight * abs(current) ** 2)
    z = state.impedance.item()
    change = (target - model) * moment
    return dict(
        x=x,
        **complex_columns("Z", z),
        **complex_columns("reference", target),
        **complex_columns("routed", model),
        **complex_columns("moment", moment),
        norm=norm,
        **complex_columns("dZ", change),
        **complex_columns("dY_mS", -1000 * change / z**2),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    path = cli.parse_args().output
    torch.set_num_threads(1)
    rows = []
    for x in POINTS:
        rows.append(measure(x))
        print(rows[-1], flush=True)
        save(path, rows)
