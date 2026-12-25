"""How much does an isolated metal support detune a 7.1 MHz doublet?

The doublet and its ladder line form one continuous conductor. All
dimensions are in metres. This is a floating installation in free space.
Use --refine for the 50 mm comparison. To reproduce the finer search
point, use --refine --gap-mm 4.44 --support-order 9 --pec.
"""

from argparse import ArgumentParser

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath

WIRE_RADIUS = 0.001
SUPPORT_RADIUS = 0.010
SPACING = 0.050
COPPER = 58e6


def doublet(level=1, *, m=1, exchange=0.0, draw_leg=None):
    """Draw the doublet, optionally replacing each central 12.6 m leg span.

    draw_leg(path, sign) extends the path between the same endpoints and
    tangents, with sign giving the vertical drawing direction.
    """
    left, right = 10 - exchange, 10 + exchange
    top, bottom = 0.010, 0.005
    path = TubePath((-left, -SPACING / 2, 15), (1, 0, 0), first=(0, 0, 1))

    # Shorter panels near turns, the same physical bend at either resolution.
    def approach(radius):
        path.line(0.2, level).line(0.2, level)
        path.line(0.3 - radius, 5 * level, grading=-3)

    def depart(radius):
        path.line(0.3 - radius, 5 * level, grading=3)
        path.line(0.2, level).line(0.2, level)

    path.line(left - 0.7, 10 * level, grading=3)
    approach(top)
    path.arc(top, (0, 0, -1), 3 * level)
    depart(top)
    if draw_leg is None:
        path.line(12.6, 10 * level)
    else:
        draw_leg(path, -1)
    approach(bottom)
    path.arc(bottom, (0, 1, 0), 3 * level)
    path.line(SPACING - 2 * bottom, 4 * level, drive=True)
    path.arc(bottom, (0, 0, 1), 3 * level)
    depart(bottom)
    if draw_leg is None:
        path.line(12.6, 10 * level)
    else:
        draw_leg(path, 1)
    approach(top)
    path.arc(top, (1, 0, 0), 3 * level)
    depart(top)
    path.line(right - 0.7, 10 * level, grading=-3)
    return path.port(WIRE_RADIUS, m=m)


def support(gap, *, m=1, panels=24):
    """Open tube from z = 2 to 14 m. Measure the gap between metal surfaces."""
    if gap <= 0 or panels < 2 or panels % 2:
        raise ValueError("use a positive gap and a positive even number of panels")
    y = SPACING / 2 + WIRE_RADIUS + SUPPORT_RADIUS + gap
    mast = TubePath((0, y, 2), (0, 0, 1), first=(1, 0, 0))
    mast.line(6, panels // 2, grading=2).line(6, panels // 2, grading=-2)
    return mast.tube(SUPPORT_RADIUS, m=m)


def antenna(*, copper=True, refine=False, support_order=None):
    level = 2 if refine else 1
    wire = doublet(level, m=level)
    order = level if support_order is None else support_order
    mast = support(0.050, m=order, panels=40 if refine else 24)
    return DefaultSolver().prepare_surfaces(
        wire,
        frequency_hz=7.1e6,
        passive_metals=(mast,),
        conductivity=(COPPER, COPPER) if copper else None,
        order=10 if refine else 8,
        mutual_order=7 if refine else 6,
    )


def measure(system, gap_mm):
    """Differentiate the fractional change in impedance, on a fixed mesh."""
    bare = system.without_passive_metals().solve()
    gap = torch.tensor(gap_mm, dtype=torch.float64, requires_grad=True)
    shift = (0, (gap - 50) / 1000, 0)
    loaded = system.solve(shifts=((0, 0, 0), shift))
    change = abs((loaded.impedance - bare.impedance) / bare.impedance)
    (slope,) = torch.autograd.grad(change, gap)
    return bare, loaded, change.item(), slope.item()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--gap-mm", type=float, default=50, help="surface clearance in mm (default 50)"
    )
    cli.add_argument(
        "--support-order",
        type=int,
        choices=range(10),
        help="highest angular order on the support, use 9 for the narrow comparison",
    )
    cli.add_argument("--pec", action="store_true", help="make both conductors perfect")
    cli.add_argument("--refine", action="store_true", help="use the mesh for the 50 mm comparison")
    args = cli.parse_args()
    if args.gap_mm <= 0:
        cli.error("give a positive distance between the metal surfaces")
    torch.set_num_threads(1)
    if args.gap_mm < 50 and not (args.refine and args.support_order == 9):
        print("Below 50 mm, check angular resolution. At 4.44 mm use --refine --support-order 9.")
    model = antenna(copper=not args.pec, refine=args.refine, support_order=args.support_order)
    bare, loaded, fraction, slope = measure(model, args.gap_mm)
    print(f"Without support    {bare.impedance.item():.5f} Ω")
    print(f"At {args.gap_mm:g} mm           {loaded.impedance.item():.5f} Ω")
    print(f"Impedance change   {100 * fraction:.5f}%")
    print(f"Gap sensitivity    {100 * slope:+.6f} percentage points/mm")
    with torch.no_grad():
        wire, mast = loaded.conductor_losses / loaded.accepted_power
        radiation = loaded.radiated_power(order=10) / loaded.accepted_power
        print(f"At 1 W accepted    {radiation:.7f} W radiated")
        print(
            f"Conductor heat     {wire * 1000:.5f} mW on the doublet, {mast * 1e6:.5f} µW on the support"
        )
