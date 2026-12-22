"""Recover the first dielectric response on two short sleeves entirely on bends."""

from argparse import ArgumentParser
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np
import torch
from torch.autograd import forward_ad

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, TubePath, align_jacket
from antsolve.solvers.joint.types import ETA

from ..born.measure import B, sample
from .check import EPS

METAL, INNER = 0.001, 0.0011
BEND, BRIDGE = 0.010, 0.010
TURN = BEND * pi / 2
HZ = 300e6


def setup(panels, m):
    # The full feed and both tips are bare. The two cuts lie 1/8 and
    # 7/8 of the way through each turn. Probe the entire annular volume
    # on each covered panel, independent of the material-current basis.
    path = TubePath((-0.09, 0, 0), (1, 0, 0))
    path.line(0.09, panels, grading=2).arc(BEND, (0, 1, 0), panels)
    path.line(BRIDGE, 2, drive=True)
    path.arc(BEND, (1, 0, 0), panels).line(0.09, panels, grading=-2)
    layer = Jacket(
        B,
        EPS,
        start=BRIDGE / 2 + TURN / 8,
        end=BRIDGE / 2 + 7 * TURN / 8,
        inner_radius=INNER,
    )
    port = align_jacket(path.port(METAL, m=m), layer)
    return DefaultSolver().prepare_surfaces(port, frequency_hz=HZ, order=8), layer


def direct(bare, rule):
    tube = bare.currents[0].surface
    # Exclude the bare first and last eighths on each arc. Integrate
    # only the first arc, using 180° symmetry to include the second.
    arc = np.flatnonzero(tube.section == 1)[1:-1]
    np.testing.assert_allclose(tube.length[arc].sum(), 0.75 * TURN, atol=1e-15)
    pts, dv, _, _ = sample(replace(tube, a=INNER), arc, *rule)
    e = bare.near_field(pts.reshape(-1, 3))[0].numpy().reshape(pts.shape)
    reaction = (dv * (e**2).sum(axis=-1)).sum()
    energy = (dv * (abs(e) ** 2).sum(axis=-1)).sum()
    return -2j * bare.k / ETA * reaction / bare.current.item() ** 2, bare.k / ETA * energy


def derivative(system, layer):
    with forward_ad.dual_level():
        one = torch.ones((), dtype=torch.complex128)
        epsilon = forward_ad.make_dual(one, -1j * one)
        state = system.solve(jacket=replace(layer, epsilon_r=epsilon))
        _, dz = forward_ad.unpack_dual(state.impedance)
        _, dp = forward_ad.unpack_dual(state.jacket_losses[0])
        return 1j * dz.item(), dp.item()


@torch.no_grad()
def generate(output):
    rows = []
    for panels, m in ((2, 1), (4, 1), (4, 2)):
        system, layer = setup(panels, m)
        bare = system.solve()
        first = direct(bare, (3, 3, 8))
        fine = direct(bare, (5, 4, 12))
        dz, dp = derivative(system, layer)
        coat = system.solve(jacket=layer)
        row = dict(
            panels=panels,
            m=m,
            **complex_columns("bare", bare.impedance),
            **complex_columns("coated", coat.impedance),
            **complex_columns("quadrature", first[0]),
            quadrature_W=first[1],
            **complex_columns("direct", fine[0]),
            direct_W=fine[1],
            **complex_columns("slope", dz),
            slope_W=dp,
            heat_W=coat.jacket_losses.item(),
            accepted_W=coat.accepted_power.item(),
            radiated_W=coat.radiated_power(order=12).item(),
        )
        print(row, flush=True)
        rows.append(row)
        save(output, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    torch.set_num_threads(1)
    generate(cli.parse_args().output)
