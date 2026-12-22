"""Uniformly driven circular turns. Measure the bare metal and response at air."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import torch
from torch.autograd import forward_ad

from experiments.assembly.records import complex_columns, save
from antsolve.solvers.joint import Jacket

from .circle import B, RADII, system

HELD = 2.5 * B


def probe(radius):
    # The +x frame direction is radially outwards on the first cut.
    m = 4
    model = system(radius, m, 12)
    bare = model.solve()
    j = bare.currents[0].j.numpy() / bare.current.item()
    rings = j[: 4 * (2 * m + 1)].reshape(4, -1)
    np.testing.assert_allclose(rings[:, 0], 1, rtol=1e-8)
    np.testing.assert_allclose(rings[:, 2::2], 0, atol=1e-8)
    np.testing.assert_allclose(rings[:, 1], rings[0, 1], rtol=1e-8)
    with forward_ad.dual_level():
        one = torch.ones((), dtype=torch.complex128)
        material = forward_ad.make_dual(one, -1j * one)
        state = model.solve(jacket=Jacket(B, material))
        z, dz = forward_ad.unpack_dual(state.impedance)
        _, dh = forward_ad.unpack_dual(state.jacket_losses[0])
        torch.testing.assert_close(z, bare.impedance, rtol=0, atol=0)
        return dict(
            R_m=radius,
            **complex_columns("bare", bare.impedance.item()),
            **complex_columns("cos", rings[:, 1].mean()),
            **complex_columns("cos2", rings[:, 3].mean()),
            **complex_columns("cos3", rings[:, 5].mean()),
            **complex_columns("cos4", rings[:, 7].mean()),
            **complex_columns("slope", 1j * dz.item()),
            heat_W=dh.item(),
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    path = cli.parse_args().output
    torch.set_num_threads(1)
    rows = []
    for radius in (*RADII, HELD):
        rows.append(probe(radius))
        print(rows[-1], flush=True)
        save(path, rows)
