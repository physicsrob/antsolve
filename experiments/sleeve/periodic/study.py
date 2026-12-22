"""Cross-check the routed jacket against meridian Maxwell above k b sqrt(|εr|)=0.05."""

from argparse import ArgumentParser
from pathlib import Path

import torch

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.axial import VoltageSpan
from antsolve.solvers.joint import Jacket

from ..axial.routed import MESHES, make_port
from .check import SPAN, cases


def solve(grid, length, a, b, eps, hz):
    layer = Jacket(b, eps)
    solver = DefaultSolver()
    if grid in ("level1", "level2"):
        state = solver.solve_dipole(
            frequency_hz=hz,
            length=length,
            radius=a,
            feed=VoltageSpan(SPAN),
            jacket=layer,
            level=int(grid[-1]),
        )
        heat = state.absorbed_power()
    else:
        panels, parts, order = (None, 3, 8) if grid == "default" else MESHES[grid]
        port = make_port(length, SPAN, a, panels, parts)
        state = solver.solve_surfaces(port, frequency_hz=hz, jacket=layer, order=order)
        heat = state.jacket_losses[0]
    return dict(
        grid=grid,
        length_m=length,
        metal_m=a,
        outer_m=b,
        **complex_columns("eps", eps),
        MHz=hz / 1e6,
        **complex_columns("Y_mS", 1000 * state.current.item()),
        **complex_columns("Fz", state.far_field([[1, 0, 0]])[0, 2]),
        heat_W=heat.item(),
        accepted_W=state.accepted_power.item(),
        radiated_W=state.radiated_power(order=16).item(),
        residual=state.relative_residual,
    )


@torch.no_grad()
def generate(output):
    rows = []
    for name, values in cases().items():
        grids = (
            ("fine", "edge") if name.startswith("dipole") else ("level1", "level2", "fine", "edge")
        )
        if name == "limit":
            grids += ("default",)
        for grid in grids:
            row = dict(case=name, **solve(grid, *values))
            rows.append(row)
            print(name, grid, row["Y_mS_re"], row["Y_mS_im"], row["heat_W"], flush=True)
            save(output, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    torch.set_num_threads(1)
    generate(cli.parse_args().output)
