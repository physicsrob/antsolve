"""Differentiate the uniform jacket at air, without perturbing the mesh."""

from argparse import ArgumentParser
from pathlib import Path

import torch
from torch.autograd import forward_ad

from examples.feeder_clearance import doublet
from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket

from .measure import B, CASES


def measure(case):
    (level, m, order), _ = CASES[case]
    port = doublet(level, m=m)
    system = DefaultSolver().prepare_surfaces(port, frequency_hz=7.1e6, order=order)
    with forward_ad.dual_level():
        one = torch.ones((), dtype=torch.complex128)
        eps = forward_ad.make_dual(one, -1j * one)
        solution = system.solve(jacket=Jacket(B, eps))
        z, dz = forward_ad.unpack_dual(solution.impedance)
        p, dp = forward_ad.unpack_dual(solution.jacket_losses[0])
        # d epsilon / d tau = -i. Divide the complex slope by -i.
        return dict(
            case=case,
            **complex_columns("Z", z.item()),
            **complex_columns("dZ", 1j * dz.item()),
            P_W=p.item(),
            dP_W=dp.item(),
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("cases", nargs="+", choices=("coarse", "axial", "angular"))
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    torch.set_num_threads(1)
    rows = []
    for name in args.cases:
        rows.append(measure(name))
        print(rows[-1], flush=True)
        save(args.output, rows)
