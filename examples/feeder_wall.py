"""What does a finite wall beside a ladder line change at 7.1 MHz?

Keep the bottom 40 mm drive and the 1 V peak feed fixed. The nearest wire
surface is 200 mm in front of the wall. No ground or metal support is present.
"""

from argparse import ArgumentParser

import numpy as np
import torch

from necneo import Modern
from necneo.solvers.joint import box, surface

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


def antenna(*, divisions=(4, 1, 8), level=1, m=1, order=8, mutual_order=6, centered=False):
    """A continuous PEC doublet and one detached, homogeneous panel in air."""
    return Modern().prepare_surfaces(
        doublet(level, m=m),
        frequency_hz=7.1e6,
        solid=panel(divisions, centered=centered),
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
    cli.add_argument("--refine", action="store_true", help="use more wall panels and wire modes")
    args = cli.parse_args()
    if not args.gap_mm > 0:
        cli.error("the panel must be separated from the wire")
    torch.set_num_threads(1)
    model = (
        antenna(divisions=(8, 1, 16), level=2, m=2, order=10, mutual_order=7)
        if args.refine
        else antenna()
    )
    bare, loaded, slope = measure(model, args.gap_mm)
    with torch.no_grad():
        heat = loaded.absorbed_power()
        error = loaded.radiated_power() + heat - loaded.accepted_power
    print(f"Without wall       {bare.impedance.item():.6f} Ω")
    print(f"With wall          {loaded.impedance.item():.6f} Ω")
    print(f"Change             {(loaded.impedance - bare.impedance).item():.6f} Ω")
    print(f"Slope of |change|  {slope * 1e3:+.6f} mΩ/mm")
    print(f"Wall heat          {heat.item() * 1e6:.5f} µW at 1 V peak")
    print(f"Power imbalance    {abs(error.item() / loaded.accepted_power.item()):.3%}")
    print("Check the small impedance change and wall heating under refinement.")
