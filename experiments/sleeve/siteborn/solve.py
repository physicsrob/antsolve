"""Take the transparent tangent, optionally saving the air currents for field sampling."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np
import torch
from torch.autograd import forward_ad as ad

from examples.feeder_wall import EPS
from experiments.assembly.records import _digest, cache, complex_columns, save
from antsolve.solvers.joint import Jacket
from antsolve.solvers.joint.types import ETA

from ..born.measure import B
from ..site.study import EARTH, GRIDS, model as site_model

CASES = {"guide": (False, True), "wire": (False, True), "wall6": (True,)}


def model(label):
    if label == "wall6":
        # Same geometry, wire and assembly orders as guide. Reuse its no-wall solve.
        return GRIDS["center"].system(ground=EARTH)
    return site_model(label)


def signature(system):
    """Include the full geometry, material, frequency and impressed source."""
    h = sha256()
    _digest(h, (system._bodies, system._earth, EPS, system._k, ETA, system._drives[0].numpy()))
    return h.hexdigest()


def save_air(path, source, z, arrays):
    """Keep the original fields usable when repeating just the material comparison."""
    if not path.exists():
        np.savez(path, source=source, z=z, **arrays)
        return
    with np.load(path, allow_pickle=False) as prior:
        if str(prior["source"]) != source:
            raise ValueError("different air model, use a fresh field directory")
        np.testing.assert_allclose(z, prior["z"], rtol=1e-10, atol=0)
        for name, values in arrays.items():
            expected = prior[name]
            if values.shape != expected.shape or not (
                np.linalg.norm(values - expected) <= 1e-9 * np.linalg.norm(expected)
            ):
                raise ValueError(f"changed {name} currents, recompute the field controls")


def measure(system, wall, folder):
    with ad.dual_level():
        unit = torch.ones((), dtype=torch.complex128)
        eps = ad.make_dual(unit, -1j * unit)
        result = system.solve(jacket=Jacket(B, eps), epsilon_r=EPS if wall else None)
        z, dz = ad.unpack_dual(result.impedance)
        heat, dp = ad.unpack_dual(result.jacket_losses[0])
        if heat.item() != 0 or dp.item() <= 0:
            raise ArithmeticError("check the jacket at air")
        row = dict(
            wall=int(wall),
            **complex_columns("Z", z.item()),
            **complex_columns("dZ", 1j * dz.item()),
            dP_W=dp.item(),
            residual=result.relative_residual,
        )
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
        arrays = dict(metal=result.currents[0].j.numpy())
        if wall:
            solid = result.currents[1]
            arrays.update(electric=solid.j.numpy(), magnetic=solid.m.numpy())
        save_air(
            folder / f"air-{int(wall)}.npz", signature(system), result.impedance.item(), arrays
        )
    print(row, flush=True)
    return row


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("grid", choices=CASES)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--currents", type=Path)
    cli.add_argument("--cache", type=Path)
    args = cli.parse_args()
    torch.set_num_threads(1)
    system = model(args.grid)
    print(f"{args.grid} {system.unknowns} unknowns", flush=True)
    with cache(args.cache):
        rows = [
            measure(system if wall else system.without_solid(), wall, args.currents)
            for wall in CASES[args.grid]
        ]
    save(args.output, [dict(grid=args.grid, **row) for row in rows])
