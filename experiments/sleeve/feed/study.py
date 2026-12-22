"""One coated doublet, two centered drive widths on each mesh and wall setting."""

import argparse
from dataclasses import replace
from pathlib import Path
from time import monotonic

import numpy as np
import torch

from examples.feeder_clearance import doublet
from examples.feeder_wall import EPS
from experiments.assembly.records import cache, complex_columns, save
from experiments.assembly.site import leg
from experiments.field.earth import EARTH
from experiments.sleeve.site.study import SITE, SLEEVE
from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, ring_current

HERE = Path(__file__).parent
# The 40 mm bridge has four original panels on the 98-panel wire.
GRIDS = {
    "guide": (SITE["guide"], (1,)),
    "split": (SITE["guide"], (0.5, 0.5)),
    "graded": (SITE["guide"], (0.1, 0.4, 0.4, 0.1)),
    "wire": (SITE["wire"], (1,)),
    "fine": (SITE["fine"], (1,)),
}


def subdivide(port, fractions):
    """Split only the driven straight panels, leaving the bends and legs intact."""
    if len(fractions) == 1:
        return port
    t = port.surface
    selected = port.drive > 0
    ids = np.repeat(np.arange(t.panels), np.where(selected, len(fractions), 1))
    mask = selected[ids]
    lengths = t.length[ids]
    origins = t.origin[ids]
    left = np.tile(np.cumsum((0, *fractions[:-1])), selected.sum())
    origins[mask] += (lengths[mask] * left)[:, None] * t.tangent[ids[mask]]
    lengths[mask] *= np.tile(fractions, selected.sum())
    joints = np.arange(len(ids) + 1)
    joints[0] = joints[-1] = -1
    tube = replace(
        t,
        origin=origins,
        length=lengths,
        joint=np.column_stack((joints[:-1], joints[1:])),
        **{key: getattr(t, key)[ids] for key in ("tangent", "e1", "e2", "curvature", "section")},
    )
    return Port(tube, port.drive[ids])


def ports(name):
    grid, fractions = GRIDS[name]
    full = subdivide(doublet(grid.level, m=grid.m), fractions)
    t = full.surface
    centers = t.origin[:, 1] + 0.5 * t.length * t.tangent[:, 1]
    active = (full.drive > 0) & (abs(centers) < 0.010)
    narrow = Port(t, active.astype(float) / t.length[active].sum())
    for port, width in zip((full, narrow), (0.040, 0.020), strict=True):
        on = np.flatnonzero(port.drive > 0)
        start = t.origin[on[0]]
        stop = t.origin[on[-1]] + t.tangent[on[-1]] * t.length[on[-1]]
        np.testing.assert_allclose(
            [start, stop], [(0, -width / 2, 1), (0, width / 2, 1)], atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(port.drive @ t.length, 1, atol=1e-14, rtol=0)
        np.testing.assert_allclose(port.drive[on], 1 / width, rtol=1e-14)
    return full, narrow


def mean_current(body, drive):
    """Independent Simpson integral, exact on each quadratic net current."""
    ids = np.flatnonzero(drive)
    a, b, c = [ring_current(body, ids, u).numpy() for u in (0.0, 0.5, 1.0)]
    lengths = body.surface.length[ids]
    return lengths @ (a + 4 * b + c) / (6 * lengths.sum())


def observe(name, wall, i, port, state):
    body = state.currents[0]
    plus, minus = (leg(body, positive) for positive in (True, False))
    current = state.current[i].item()
    mean = mean_current(body, port.drive)
    split = state.power_split(order=10)
    return dict(
        grid=name,
        panels=body.surface.panels,
        drive_mm=(40, 20)[i],
        driven=int(np.count_nonzero(port.drive)),
        wall=int(wall),
        **complex_columns("Z", 1 / current),
        **complex_columns("I", current),
        **complex_columns("mean", mean),
        **complex_columns("cross", state.current[1 - i]),
        **complex_columns("C", (plus + minus) / 2),
        **complex_columns("D", (plus - minus) / 2),
        feed_W=state.accepted_power.item(),
        wall_W=state.absorbed_power(order=10).item(),
        jacket_W=state.jacket_losses.item(),
        sky_W=split.radiated.item(),
        prop_W=split.ground_propagating.item(),
        evan_W=split.ground_evanescent.item(),
        residual=state.relative_residual,
    )


@torch.no_grad()
def solve(name, folder):
    start = monotonic()
    sources = ports(name)
    grid, _ = GRIDS[name]
    system = DefaultSolver().prepare_surfaces(
        sources,
        frequency_hz=7.1e6,
        solid=grid.wall(),
        ground=EARTH,
        ground_order=10,
        order=grid.order,
        mutual_order=grid.mutual,
        limit_bytes=3 * 2**30,
    )
    print(name, system.unknowns, "unknowns", flush=True)
    rows = []
    placements = [(0, system.without_solid(), None), (1, system, EPS)]
    if name == "fine":
        placements.append((2, system, 1.0))  # Same surface filled with air.
    for wall, model, epsilon in placements:
        states = model.solve_drives(((1.0, 0.0), (0.0, 1.0)), epsilon_r=epsilon, jacket=SLEEVE)
        print(
            name,
            wall,
            "Z",
            [1 / s.current[i].item() for i, s in enumerate(states)],
            f"in {monotonic() - start:.2f} s",
            flush=True,
        )
        for i, state in enumerate(states):
            rows.append(observe(name, wall, i, sources[i], state))
            save(folder / f"{name}.csv", rows)
        print(name, wall, "observed", f"in {monotonic() - start:.2f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grids", nargs="+", choices=GRIDS)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        for name in args.grids:
            solve(name, args.out)
