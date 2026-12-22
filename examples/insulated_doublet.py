"""Which matters more at 7.1 MHz, the insulation thickness or the wall position?

The copper doublet, both legs and the continuous 40 mm drive share one
unbroken jacket. Hold the wire axes fixed as the jacket grows. Positive
wall motion increases the distance to the feeder. Use --refine for the
second wire and wall meshes.
"""

from argparse import ArgumentParser

import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import Jacket

if __package__:
    from .feeder_clearance import COPPER, WIRE_RADIUS, doublet
    from .feeder_wall import EPS, panel
else:
    from feeder_clearance import COPPER, WIRE_RADIUS, doublet
    from feeder_wall import EPS, panel


def installation(*, refine=False):
    divisions = (10, 1, 20) if refine else (8, 1, 16)
    return DefaultSolver().prepare_surfaces(
        doublet(level=2 if refine else 1),
        frequency_hz=7.1e6,
        conductivity=COPPER,
        solid=panel(divisions, centered=True),
        ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005),
        order=10 if refine else 8,
        mutual_order=7 if refine else 6,
        limit_bytes=6 * 2**30,
    )


def insulation(thickness_mm):
    return Jacket(outer_radius=WIRE_RADIUS + thickness_mm / 1000, epsilon_r=2.3 - 0.01j)


def with_wall(model, thickness_mm, motion_mm):
    return model.solve(
        jacket=insulation(thickness_mm),
        epsilon_r=EPS,
        shifts=((0, 0, 0), (0, motion_mm / 1000, 0)),
    )


def measure(model, thickness_mm=0.5, motion_mm=0.0):
    base = model.without_solid().solve(jacket=insulation(thickness_mm))
    thickness = torch.tensor(thickness_mm, dtype=torch.float64, requires_grad=True)
    motion = torch.tensor(motion_mm, dtype=torch.float64, requires_grad=True)
    loaded = with_wall(model, thickness, motion)
    slopes = torch.autograd.grad(loaded.impedance.imag, (thickness, motion))
    return base, loaded, slopes


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    model = installation(refine=args.refine)
    base, loaded, (stock, wall) = measure(model)
    print(f"Without wall        {base.impedance.item():.5f} Ω")
    print(f"With wall           {loaded.impedance.item():.5f} Ω")
    print(f"Wall contribution   {(loaded.impedance - base.impedance).item():.5f} Ω")
    print("First-order estimates for the change in input reactance")
    print(f"  0.05 mm more insulation   {0.05 * stock.item():+.4f} Ω")
    print(f"  Wall 10 mm farther away  {10 * wall.item():+.4f} Ω")
    with torch.no_grad():
        outgoing = loaded.power_split(order=10)
        copper = loaded.conductor_losses.sum()
        jacket = loaded.jacket_losses.sum()
        panel_heat = loaded.absorbed_power(order=10)
        work = loaded.accepted_power
        total = outgoing.total + copper + jacket + panel_heat
        print(f"At 1 V peak the feed supplies {work.item() * 1e6:.4f} µW")
        print(
            f"  Sky {outgoing.radiated.item() * 1e6:.4f} µW, soil {outgoing.ground.item() * 1e6:.4f} µW"
        )
        print(
            f"  Copper {copper.item() * 1e6:.4f} µW, jacket {jacket.item() * 1e6:.4f} µW, wall {panel_heat.item() * 1e9:.4f} nW"
        )
        print(f"Relative power imbalance {abs(total / work - 1).item():.3g}")
