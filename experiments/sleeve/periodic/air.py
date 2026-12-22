"""Integrate the bare loop electric field in the prospective jacket volume."""

from argparse import ArgumentParser
from itertools import product
from pathlib import Path

import numpy as np
import torch
from torch.autograd import forward_ad

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket
from antsolve.solvers.joint.types import ETA
from research.validation.roundloops.model import COATED, Mesh, square

from ..born.measure import sample
from .check import C

# Highest measured perimeter in wavelengths. At air kb itself exceeds 0.05.
X = 1.01678
B = COATED.jacket_radius
MESHES = {
    "coarse": Mesh(half=3, turn=2, drive=2, order=8),
    "main": Mesh(),
}
RULES = {"base": (4, 6, 8), "dense": (6, 8, 12)}


def direct(state, rule):
    t = state.currents[0].surface
    # The feed reverses on reflection in z. Both electric reactions
    # are even. Select only the half above z=0, split at drive centre.
    z = t.frame(np.arange(t.panels), 0.5)[0][:, 2]
    panels = np.flatnonzero(z > 0)
    assert len(panels) * 2 == t.panels
    pts, dv, _, _ = sample(t, panels, *rule, outer=B)
    # The first frame axis is in the loop plane throughout the bend.
    # Fold the azimuthal rule in y and count both sides of the loop.
    last = rule[-1] // 2 + 1
    pts = pts[..., :last, :]
    dv = dv[..., :last] * 2
    dv[..., 1:-1] *= 2
    volume = np.pi * (B**2 - t.a**2) * COATED.perimeter
    np.testing.assert_allclose(dv.sum(), volume, rtol=2e-7, atol=0)

    field = state.near_field(pts.reshape(-1, 3))[0].numpy().reshape(pts.shape)
    probe = pts[:, 0, -1, 1]
    for mirror, sign in (([1, 1, -1], -1), ([1, -1, 1], 1)):
        reflected = state.near_field(probe * mirror)[0].numpy()
        expected = field[:, 0, -1, 1] * mirror * sign
        np.testing.assert_allclose(reflected, expected, rtol=1e-5, atol=1e-6)
    reaction = np.sum(field**2 * dv[..., None])
    energy = np.sum(abs(field) ** 2 * dv[..., None])
    dz = -1j * state.k / ETA * reaction / state.current.item() ** 2
    return dz, state.k / (2 * ETA) * energy


def slopes(system, bare):
    with forward_ad.dual_level():
        one = torch.ones((), dtype=torch.complex128)
        eps = forward_ad.make_dual(one, -1j * one)
        state = system.solve(jacket=Jacket(B, eps))
        z, dz = forward_ad.unpack_dual(state.impedance)
        p, dp = forward_ad.unpack_dual(state.jacket_losses[0])
        torch.testing.assert_close(z, bare.impedance, rtol=0, atol=0)
        assert p.item() == 0
        return 1j * dz.item(), dp.item()


def projection(system, output):
    """Direct radiation from a finite-contrast loop at the same frequency."""
    from ..projection.sources import solve
    from ..projection.study import measure

    edges = np.array(list(product((-1, 1), repeat=3))) / np.sqrt(3)
    rays = np.vstack((np.eye(3), -np.eye(3), edges))
    layer = Jacket(B, 2.3 - 0.01j)
    source = solve(system, layer, None)
    rows = measure("loop", system, layer, source, orders=(13, 17), stations=[("far", rays)])
    save(output, list(rows))


def rows(mesh, far):
    grid = MESHES[mesh]
    port = square(COATED, grid)
    system = DefaultSolver().prepare_surfaces(
        port, frequency_hz=X * C / COATED.perimeter, order=grid.order
    )
    bare = system.solve()
    model, watts = slopes(system, bare)
    print(mesh, bare.impedance.item(), model, watts, flush=True)
    if mesh == "main" and far is not None:
        projection(system, far)
    for key, rule in RULES.items():
        if key == "dense" and mesh != "main":
            continue
        dz, heat = direct(bare, rule)
        print(key, dz, heat, abs(model / dz - 1), watts / heat - 1, flush=True)
        yield dict(
            mesh=mesh,
            panels=port.surface.panels,
            m=grid.m,
            order=grid.order,
            rule=key,
            x=X,
            **complex_columns("Z", bare.impedance.item()),
            **complex_columns("slope", model),
            **complex_columns("integral", dz),
            heat_W=watts,
            integral_W=heat,
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("meshes", choices=MESHES, nargs="+")
    cli.add_argument("--far", type=Path)
    args = cli.parse_args()
    torch.set_num_threads(1)
    data = []
    for name in args.meshes:
        for row in rows(name, args.far):
            data.append(row)
            save(args.output, data)
