"""Compare air, dielectric shift and heat around four closed circular turns."""

from argparse import ArgumentParser
from math import pi, sqrt
from pathlib import Path

import numpy as np
import torch

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, Port, TubePath

from .check import A, B, K_PER_HZ, LENGTH
from .torus import reference

EPS = 2.3 - 0.01j
K = 0.08999 / (B * sqrt(abs(EPS)))
RADII = (1.5 * B, 2 * B, 3 * B, LENGTH / (2 * pi))


def exact(radius, modes, order):
    bare, loss, air = reference(radius, A, B, K, 1, modes=modes, order=order)
    if abs(loss / air) > 1e-6:
        raise ArithmeticError("loss in the air control")
    loaded, heat, power = reference(radius, A, B, K, EPS, modes=modes, order=order)
    return bare, loaded, heat, air, power


def system(radius, modes, order, *, wave=K):
    x, y = np.eye(3)[:2]
    path = TubePath(radius * x, y, first=x)
    for tangent in (-x, -y, x, y):
        path.arc(radius, tangent, 1)
    tube = path.tube(A, m=modes, closed=True)
    port = Port(tube, np.full(tube.panels, 1 / (2 * pi * radius)))
    return DefaultSolver().prepare_surfaces(port, frequency_hz=wave / K_PER_HZ, order=order)


def routed(radius, modes, order):
    model = system(radius, modes, order)
    bare = model.solve()
    loaded = model.solve(jacket=Jacket(B, EPS))
    return (
        bare.impedance.item(),
        loaded.impedance.item(),
        loaded.jacket_losses.item(),
        bare.radiated_power(order=16).item(),
        loaded.radiated_power(order=16).item(),
    )


@torch.no_grad()
def generate(output, radii=RADII):
    rows = []
    for radius in radii:
        for method, modes, order in (
            (exact, 10, 24),
            (exact, 18, 40),
            (routed, 2, 8),
            (routed, 4, 12),
        ):
            result = method(radius, modes, order)
            bare, loaded, heat, air, power = result
            print(
                radius / B,
                method.__name__,
                modes,
                "Z",
                loaded,
                "shift",
                loaded - bare,
                "heat",
                heat,
                flush=True,
            )
            rows.append(
                dict(
                    R_m=radius,
                    method=method.__name__,
                    modes=modes,
                    order=order,
                    **complex_columns("bare", bare),
                    **complex_columns("loaded", loaded),
                    heat_W=heat,
                    bare_W=air,
                    loaded_W=power,
                )
            )
            save(output, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--holdout", action="store_true", help="only the reserved 2.5b radius")
    torch.set_num_threads(1)
    args = cli.parse_args()
    generate(args.output, (2.5 * B,) if args.holdout else RADII)
