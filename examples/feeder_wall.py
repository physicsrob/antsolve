"""What does a finite wall beside a ladder line change at 7.1 MHz?

Keep the bottom 40 mm drive and the 1 V peak feed fixed. The nearest wire
surface is 200 mm in front of the wall. Use --soil to put a lossy half-space
under the entire assembly. The baseline always keeps the same ground.
"""

from argparse import ArgumentParser

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import box, surface

if __package__:
    from .feeder_clearance import doublet
else:
    from feeder_clearance import doublet


EPS = 4 - 0.2j
CENTER = (0.0, 0.301, 2.5)
SIZE = (1.2, 0.15, 2.4)


def panel(divisions, *, centered=False):
    """Put more triangles in front of the wires, keeping the outer faces fixed."""
    body = box(CENTER, SIZE, divisions)
    if not centered:
        return body
    points = body.points.copy()
    half = SIZE[0] / 2
    distance = 0.201  # Nearest wire centre to front face before translating the panel.
    x = points[:, 0]
    inside = np.abs(x) < half
    x[inside] = distance * np.sinh(x[inside] / half * np.arcsinh(half / distance))
    return surface(points, body.triangles, closed=True)


def antenna(
    *,
    divisions=(8, 1, 16),
    level=1,
    m=1,
    order=8,
    mutual_order=6,
    centered=True,
    ground=None,
    ground_order=10,
):
    """A continuous PEC doublet and one detached, homogeneous panel."""
    return DefaultSolver().prepare_surfaces(
        doublet(level, m=m),
        frequency_hz=7.1e6,
        solid=panel(divisions, centered=centered),
        ground=ground,
        ground_order=ground_order,
        order=order,
        mutual_order=mutual_order,
    )


def measure(model, gap_mm):
    """Solve with the wall at a chosen clearance and differentiate the impedance change."""
    bare = model.without_solid().solve()
    gap = torch.tensor(gap_mm, dtype=torch.float64, requires_grad=True)
    dy = (gap - 200.0) / 1000
    loaded = model.solve(shifts=((0, 0, 0), (0, dy, 0)), epsilon_r=EPS)
    change = abs(loaded.impedance - bare.impedance)
    (slope,) = torch.autograd.grad(change, gap)
    return bare, loaded, slope.item()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--gap-mm", type=float, default=200, help="clearance from the nearest wire")
    cli.add_argument("--refine", action="store_true", help="increase wall and wire resolution")
    cli.add_argument("--soil", action="store_true", help="include soil beneath the wire and wall")
    args = cli.parse_args()
    if not args.gap_mm > 0:
        cli.error("the panel must be separated from the wire")
    torch.set_num_threads(1)
    ground = Soil(epsilon_r=13, conductivity_s_per_m=0.005) if args.soil else None
    model = (
        antenna(divisions=(10, 1, 20), level=2, order=10, mutual_order=7, ground=ground)
        if args.refine
        else antenna(ground=ground)
    )
    bare, loaded, slope = measure(model, args.gap_mm)
    with torch.no_grad():
        heat = loaded.absorbed_power()
        split = loaded.power_split(order=10)
        error = split.total + heat - loaded.accepted_power
    print(f"Without wall       {bare.impedance.item():.6f} Ω")
    print(f"With wall          {loaded.impedance.item():.6f} Ω")
    print(f"Change             {(loaded.impedance - bare.impedance).item():.6f} Ω")
    print(f"Slope of |change|  {slope * 1e3:+.6f} mΩ/mm")
    print(f"Wall heat          {heat.item() * 1e9:.4f} nW at 1 V peak")
    if args.soil:
        print(f"Power into soil    {split.ground.item() * 1e6:.4f} µW at 1 V peak")
    print(f"Power imbalance    {abs(error.item() / loaded.accepted_power.item()):.3%}")
    print("Compare the change in impedance and wall heating as you refine the mesh.")
