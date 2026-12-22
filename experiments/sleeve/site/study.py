"""Solve the continuous insulated feeder above soil with and without the wall."""

from argparse import ArgumentParser
from dataclasses import asdict, replace
from pathlib import Path
from time import monotonic

import torch
from torch.autograd import forward_ad as ad

from examples.feeder_clearance import COPPER, doublet
from examples.feeder_wall import EPS
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket
from ...assembly.records import ZERO, cache, complex_columns, save
from ...assembly.site import leg
from ...field.earth import EARTH
from ...field.panel import GRIDS

SLEEVE = Jacket(0.0015, 2.3 - 0.01j)
FINE = GRIDS["refine"]
BASE = GRIDS["center8"]
SITE = {
    "guide": BASE,
    "fine": FINE,
    "wire": replace(FINE, nx=8, nz=16),
    "angular": replace(FINE, nx=8, nz=16, m=2),
    "ground": FINE,
    "copper": FINE,
    "copper_guide": BASE,
    "bare": FINE,
    "bare_guide": BASE,
    "copper_bare": FINE,
    "copper_bare_guide": BASE,
}


def model(label):
    grid = SITE[label]
    return DefaultSolver().prepare_surfaces(
        doublet(grid.level, m=grid.m),
        frequency_hz=7.1e6,
        solid=grid.wall(),
        ground=EARTH,
        ground_order=14 if label == "ground" else 10,
        conductivity=COPPER if label.startswith("copper") else None,
        order=grid.order,
        mutual_order=grid.mutual,
        limit_bytes=6 * 2**30,
    )


def read(state, prefix, order):
    split = state.power_split(order=order)
    plus, minus = (leg(state.currents[0], p) for p in (True, False))
    values = dict(
        **complex_columns("Z", state.impedance),
        **complex_columns("nearer", plus),
        **complex_columns("farther", minus),
        **complex_columns("C", (plus + minus) / 2),
        **complex_columns("D", (plus - minus) / 2),
        feed_W=state.accepted_power.item(),
        sky_W=split.radiated.item(),
        prop_W=split.ground_propagating.item(),
        evan_W=split.ground_evanescent.item(),
        wall_W=state.absorbed_power(order=order).item(),
        metal_W=state.conductor_losses.item(),
        jacket_W=state.jacket_losses.item(),
        residual=state.relative_residual,
    )
    return {prefix + key: val for key, val in values.items()}


def measure(label):
    system = model(label)
    jacket = None if "bare" in label else SLEEVE
    start = monotonic()
    print(f"{label} {system.unknowns} unknowns", flush=True)
    base = system.without_solid().solve(jacket=jacket)
    print(f"  without wall {base.impedance.item():.8f} Ω in {monotonic() - start:.1f}s", flush=True)
    with ad.dual_level():
        unit = torch.tensor(1.0, dtype=torch.float64)
        y = ad.make_dual(unit * 0, unit)
        loaded = system.solve(jacket=jacket, shifts=(ZERO, (0, y, 0)), epsilon_r=EPS)
        slope = ad.unpack_dual(loaded.impedance).tangent.item()
    delta = (loaded.impedance - base.impedance).item()
    print(f"  ΔZ {delta:.9f} Ω, slope {slope:.9f} Ω/m in {monotonic() - start:.1f}s", flush=True)
    ghost = None
    if label in ("guide", "fine"):
        vacuum = system.solve(jacket=jacket, epsilon_r=1.0)
        ghost = (vacuum.impedance - base.impedance).item()
        print(f"  transparent wall {ghost:.9f} Ω in {monotonic() - start:.1f}s", flush=True)
    row = dict(
        name=label,
        unknowns=system.unknowns,
        **asdict(SITE[label]),
        earth_order=14 if label == "ground" else 10,
        **complex_columns("dZ", delta),
        **complex_columns("dy_Z", slope),
        ghost_re="" if ghost is None else ghost.real,
        ghost_im="" if ghost is None else ghost.imag,
        **read(base, "base_", 10),
        **read(loaded, "", 10),
    )
    print(
        f"  Wall {row['wall_W'] * 1e9:.6g} nW, jacket {row['jacket_W'] * 1e6:.6g} µW in {monotonic() - start:.1f}s",
        flush=True,
    )
    return row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("labels", choices=SITE, nargs="+")
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        for label in args.labels:
            save(args.out / f"{label}.csv", [measure(label)])
