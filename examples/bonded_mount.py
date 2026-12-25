"""435 MHz installed beam with a welded boom and downward mast.

Compared with the separated beam, the mast meets the boom at y=40 mm,
has a 6 mm radius, and ends at the junction (z=0) at its upper end.
"""

from argparse import ArgumentParser
from math import ceil, hypot
from operator import index

import torch

from antsolve.solvers.joint import TubeProfile, welded_tubes

if __package__:
    from . import installed_beam
else:
    import installed_beam


CUT_PANELS = 10


def beam(mast_x_mm, *, lengths_mm=installed_beam.STOCK_MM, level=1, m=1, around=8, axial=1):
    """Return the drive and passive conductors for the given rod lengths in mm."""
    if mast_x_mm not in (-70, 70):
        raise ValueError("supported welded mast positions are -70 and +70 mm")
    axial = index(axial)
    if axial < 1:
        raise ValueError("axial must be a positive integer")

    x, y = mast_x_mm / 1000, installed_beam.BOOM_Y_MM / 1000
    radius = installed_beam.BOOM_RADIUS_MM / 1000
    port, rods = installed_beam.beam(lengths_mm=lengths_mm, level=level, m=m)
    # The rods are vertical and centered at z=0, within the mast's axial span.
    for rod in (port.surface, *rods):
        rod_x, rod_y = rod.origin[0, :2]
        if hypot(x - rod_x, y - rod_y) <= radius + rod.a:
            raise ValueError("mast must have a positive gap to the rods")

    arms = []
    for sign in (-1, 1):
        length = (installed_beam.BOOM_HALF_MM - sign * mast_x_mm) / 1000
        profile = TubeProfile(radius).line(length, ceil(length / 0.03) * axial)
        arms.append(((sign, 0, 0), profile))
    drop = -installed_beam.MAST_SAMPLE_MM / 1000
    length = -installed_beam.MAST_BOTTOM_MM / 1000
    mast = TubeProfile(radius).line(drop, CUT_PANELS * axial).line(length - drop, 17 * axial)
    arms.append(((0, 0, -1), mast))
    mount = welded_tubes((x, y, 0), arms, around=around)
    return port, (*rods, mount.surface), mount


def measure(mast_x_mm, *, lengths_mm=installed_beam.STOCK_MM, level=1, m=1,
            around=8, axial=1, order=8, mutual_order=6, power_order=16):
    """Solve the installed beam and report peak phasors and power in watts."""
    port, passive, mount = beam(mast_x_mm, lengths_mm=lengths_mm, level=level, m=m,
                                around=around, axial=axial)
    state = installed_beam.solve(port, passive, order=order, mutual_order=mutual_order)
    body = state.currents[-1]
    cuts = [mount.current(body, i) for i in range(3)]
    seams = tuple(cut[0].item() for cut in cuts)
    mast_current = -cuts[2][CUT_PANELS * axial].item()
    result = installed_beam.summarize(state, mast_current=mast_current, power_order=power_order)
    return dict(result, seam_currents_a=seams, seam_sum_a=sum(seams))


def main():
    torch.set_num_threads(1)
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("mast_x_mm", type=int, choices=(-70, 70))
    cli.add_argument("--level", type=int, default=1)
    cli.add_argument("--m", type=int, default=1)
    cli.add_argument("--around", type=int, default=8)
    cli.add_argument("--axial", type=int, default=1)
    cli.add_argument("--order", type=int, default=8)
    cli.add_argument("--mutual-order", type=int, default=6)
    cli.add_argument("--power-order", type=int, default=16)
    result = measure(**vars(cli.parse_args()))
    print(f"Z {result['impedance_ohm']:.4g} ohm | SWR {result['swr']:.3f}")
    print(installed_beam.gain_line(result))
    print(f"Mast current at z=-300 mm toward +z {abs(result['mast_current_a']):.4g} A peak "
          f"at {result['mast_phase_deg']:.1f}°")
    seams = ", ".join(f"{current:.4g}" for current in result["seam_currents_a"])
    print(f"Outward seam currents ({seams}) A peak | sum {result['seam_sum_a']:.3g} A")
    print(f"Radiated {result['radiated_power_w']:.4g} W / accepted "
          f"{result['accepted_power_w']:.4g} W ({result['energy_error']:+.2%} difference)")


if __name__ == "__main__":
    main()
