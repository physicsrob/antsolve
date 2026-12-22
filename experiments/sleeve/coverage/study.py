"""Change the insulating sleeve without altering the wire or its continuous drive."""

from argparse import ArgumentParser
from pathlib import Path

import torch

from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.axial import VoltageSpan
from antsolve.solvers.joint import Jacket, TubePath

from .check import CASES, EPS, HZ, LENGTH, OUTER, RADIUS, SPAN


def jacket(case):
    if case == "bare":
        return None
    start, strip, gap = CASES[case]
    return Jacket(OUTER, EPS, start=start, end=LENGTH / 2 - strip, inner_radius=RADIUS + gap)


def graded_port(n):
    # Use identical physical panel cuts across all jackets. Grade toward
    # changes in material as well as the feed edges and the metal rims.
    positive = [SPAN / 2, 0.002, 0.004, LENGTH / 2 - 0.004, LENGTH / 2]
    edges = [-x for x in reversed(positive)] + positive
    path = TubePath((0, 0, -LENGTH / 2), (0, 0, 1))
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        if lo < 0 < hi:
            path.line(SPAN, n, drive=True)
            continue
        parts = n if hi - lo > 0.01 else n // 2
        path.line((hi - lo) / 2, parts, grading=3)
        path.line((hi - lo) / 2, parts, grading=-3)
    return path.port(RADIUS, m=0)


def record(case, grid, state, heat):
    spec = jacket(case)
    return dict(
        case=case,
        grid=grid,
        inner_m=0 if spec is None else spec.inner_radius,
        start_m=0 if spec is None else spec.start,
        end_m=0 if spec is None else spec.end,
        **complex_columns("Z", state.impedance),
        **complex_columns("Fz", state.far_field([[1, 0, 0]])[0, 2]),
        heat_W=heat.item(),
        accepted_W=state.accepted_power.item(),
        radiated_W=state.radiated_power(order=16).item(),
        residual=state.relative_residual,
    )


@torch.no_grad()
def generate(method, output):
    rows = []
    for grid in (2, 3) if method == "axial" else (12, 24):
        if method == "routed":
            system = DefaultSolver().prepare_surfaces(graded_port(grid), frequency_hz=HZ, order=10)
        for case in CASES:
            if method == "axial":
                state = DefaultSolver().solve_dipole(
                    frequency_hz=HZ,
                    length=LENGTH,
                    radius=RADIUS,
                    feed=VoltageSpan(SPAN),
                    jacket=jacket(case),
                    level=grid,
                    limit_bytes=4 << 30,
                )
                heat = state.absorbed_power()
            else:
                state = system.solve(jacket=jacket(case))
                heat = state.jacket_losses[0]
            rows.append(record(case, grid, state, heat))
            print(method, grid, case, state.impedance.item(), heat.item(), flush=True)
            save(output, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("method", choices=("axial", "routed"))
    cli.add_argument("output", type=Path)
    options = cli.parse_args()
    torch.set_num_threads(1)
    generate(options.method, options.output)
