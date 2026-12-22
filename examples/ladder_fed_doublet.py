"""Move a wall beside an insulated feeder. What changes at the tuner?

Use --clearance-mm for the air space from plastic to wall, --refine
for a second mesh or --wire-factor to split just the wire panels
beside the wall. Distances in the model are in metres.
"""

from argparse import ArgumentParser
from math import isfinite

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import Jacket, box, ladder_fed_doublet, subdivide_tube
from antsolve.solvers.joint.feeder import pair_currents


def installation(clearance_mm=200.0, *, refine=False, wire_factor=1):
    """A 20 m doublet with a 14 m feeder on 50 mm centers above soil."""
    if not isfinite(clearance_mm) or clearance_mm <= 0:
        raise ValueError("give a positive finite air clearance")
    spacing = 0.050
    a, b = -spacing / 2, spacing / 2
    cover = Jacket(outer_radius=0.0015, epsilon_r=2.3 - 0.01j)
    antenna = ladder_fed_doublet(
        (-10, a, 15),
        (10, b, 15),
        feed=((0, a, 1), (0, b, 1)),
        line_vector=(0, 0, 14),
        radius=0.001,
        arm_bend_radius=0.010,
        feed_bend_radius=0.005,
        arm_panels=24 if refine else 18,
        line_panels=32 if refine else 24,
        bend_panels=4 if refine else 3,
        drive_panels=6 if refine else 4,
        m=1,
    )
    if wire_factor != 1:
        # Hold the original drive, turns, arms, wall mesh and integration orders fixed.
        t = antenna.surface
        z = t.frame(np.arange(t.panels), 0.5)[0][:, 2]
        antenna = subdivide_tube(antenna, np.where((1.3 <= z) & (z <= 4.2), wire_factor, 1))
    depth = 0.150
    front = b + cover.outer_radius + clearance_mm / 1000
    wall = box(
        (0, front + depth / 2, 2.5),
        (1.2, depth, 2.4),
        divisions=(10, 1, 20) if refine else (8, 1, 16),
    )
    site = DefaultSolver().prepare_surfaces(
        antenna,
        frequency_hz=7.1e6,
        conductivity=58e6,
        solid=wall,
        ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005),
        order=10 if refine else 8,
        mutual_order=7 if refine else 6,
    )
    return antenna, site, cover


def measure(clearance_mm=200.0, *, refine=False, wire_factor=1):
    """Compare two placements with the same metal, insulation, source and soil."""
    antenna, site, cover = installation(clearance_mm, refine=refine, wire_factor=wire_factor)
    without = site.without_solid().solve(jacket=cover)
    motion_mm = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
    fixed = (0, 0, 0)
    move_wall = (0, motion_mm / 1000, 0)
    loaded = site.solve(jacket=cover, epsilon_r=4 - 0.2j, shifts=(fixed, move_wall))
    (slope,) = torch.autograd.grad(loaded.impedance.imag, motion_mm)
    with torch.no_grad():
        pair = pair_currents(loaded, *antenna.legs(), [8.0], direction=(0, 0, 1))
    return without.impedance.item(), loaded.impedance.item(), slope.item(), pair.common.item()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--clearance-mm", type=float, default=200)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--wire-factor", type=int, default=1)
    args = parser.parse_args()
    torch.set_num_threads(1)
    base, loaded, slope, common = measure(
        args.clearance_mm, refine=args.refine, wire_factor=args.wire_factor
    )
    print(f"Without wall         {base:.4f} Ω")
    print(f"With wall            {loaded:.4f} Ω")
    print(f"Wall contribution    {loaded - base:.4f} Ω")
    print(f"Reactance slope      {slope * 1000:+.3f} mΩ/mm of extra clearance")
    print(f"Common current       {abs(common) * 1e6:.3f} µA per wire at 8 m, 1 V peak drive")
