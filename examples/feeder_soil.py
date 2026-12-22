"""How much power reaches the sky from a doublet over lossy soil?

A continuous two-wire feeder runs beside an isolated metal support. The
lowest point is one metre above ground before changing the height.
"""

from argparse import ArgumentParser

import torch

from antsolve import DefaultSolver
from antsolve.design import Soil

if __package__:
    from .feeder_clearance import COPPER, doublet, support
else:
    from feeder_clearance import COPPER, doublet, support


def antenna(*, refine=False, copper=False, ground_order=10):
    """The primary mesh and a check with finer cuts along the doublet."""
    return DefaultSolver().prepare_surfaces(
        doublet(3 if refine else 2, m=2),
        frequency_hz=7.1e6,
        passive_metals=(support(0.050, m=2, panels=40),),
        ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005),
        conductivity=(COPPER, COPPER) if copper else None,
        order=10,
        mutual_order=7,
        ground_order=ground_order,
    )


def measure(model, lift_m, gap_mm, *, sensitivity=False):
    """Lift both bodies together and move the support sideways by itself."""
    height = torch.tensor(lift_m, dtype=torch.float64, requires_grad=sensitivity)
    gap = torch.tensor(gap_mm, dtype=torch.float64, requires_grad=sensitivity)
    bare = model.without_passive_metals().solve(shifts=((0, 0, lift_m),))
    tx = model.solve(shifts=((0, 0, height), (0, (gap - 50) / 1000, height)))
    effect = abs(tx.impedance - bare.impedance)
    slopes = torch.autograd.grad(tx.impedance.real, (height, gap)) if sensitivity else None
    return bare, tx, effect.item(), slopes


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--lift-m", type=float, default=0.0, help="upward translation of both conductors"
    )
    cli.add_argument("--gap-mm", type=float, default=50.0, help="wire-to-support clearance in mm")
    cli.add_argument(
        "--refine", action="store_true", help="refine the wire and retain the same support mesh"
    )
    cli.add_argument("--copper", action="store_true", help="include skin losses in both conductors")
    cli.add_argument("--order", type=int, default=10, help="ground integration order, 6 through 24")
    cli.add_argument("--sensitivity", action="store_true", help="differentiate feed resistance")
    args = cli.parse_args()
    if args.gap_mm < 50:
        cli.error("this example uses a support mesh for gaps of at least 50 mm")
    torch.set_num_threads(1)
    system = antenna(refine=args.refine, copper=args.copper, ground_order=args.order)
    bare, tx, effect, slopes = measure(
        system, args.lift_m, args.gap_mm, sensitivity=args.sensitivity
    )
    with torch.no_grad():
        power = tx.power_split(order=args.order)
        metal = tx.conductor_losses.sum()
        accepted = tx.accepted_power.item()
        error = (power.total + metal).item() / accepted - 1
    print(f"Without support     {bare.impedance.item():.5f} Ω")
    print(f"With support        {tx.impedance.item():.5f} Ω")
    print(f"Size of change      {effect:.5f} Ω")
    if slopes is not None:
        print(f"Resistance vs lift  {slopes[0].item():+.5f} Ω/m")
        print(f"Resistance vs gap   {slopes[1].item():+.5f} Ω/mm")
    print("For one accepted watt")
    for name, watts in (
        ("Sky", power.radiated),
        ("Soil, propagating", power.ground_propagating),
        ("Soil, evanescent", power.ground_evanescent),
        ("Conductors", metal),
    ):
        print(f"  {name:18} {1000 * watts.item() / accepted:10.5f} mW")
    print(f"Power imbalance     {abs(error):.4%}")
