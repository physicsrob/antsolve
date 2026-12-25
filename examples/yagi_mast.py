"""Compare a 14-element 70 cm Yagi with and without floating supports.

The starting design uses Martin Steyer's 4 mm rod dimensions (DK7ZB).
https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm

The driven rod is continuous through a centered 12 mm voltage span oriented
along +z. This free-space model uses open circular PEC tubes, while
yagi_rejection.py uses a wire benchmark. The electrically isolated metal boom
and mast are hypothetical supports. The original design uses PVC.
"""

from argparse import ArgumentParser
from operator import index

import torch

from antsolve.solvers.joint import TubePath, round_dipole

if __package__:
    from .installed_beam import mast_current_at_cut, solve, summarize
    from .yagi_rejection import LENGTH_MM, POSITION_MM
else:
    from installed_beam import mast_current_at_cut, solve, summarize
    from yagi_rejection import LENGTH_MM, POSITION_MM


# Rounded redesign from yagi-default.nec and docs/yagi.md, in millimetres.
REDESIGN_X_MM = (0, 146, 194, 332, 564, 820, 1080, 1361, 1646, 1908, 2197, 2507, 2750, 2980)
REDESIGN_LENGTH_MM = (339, 338, 317, 304, 296, 293, 290, 287, 287, 286, 276, 282, 285, 266)


def beam(redesign=False, mounted=True, *, level=1, m=1):
    """Return the driven port and passive tubes in element, boom, mast order."""
    level = index(level)
    if level < 1:
        raise ValueError("level must be a positive integer")
    positions, lengths = (
        (REDESIGN_X_MM, REDESIGN_LENGTH_MM) if redesign
        else (POSITION_MM.tolist(), LENGTH_MM.tolist())
    )
    radius = 0.002
    x, half = positions[1] / 1000, lengths[1] / 2000
    port = round_dipole(
        (x, 0, -half), (x, 0, half), radius=radius, span=0.012,
        arm=6 * level, parts=2 * level, grading=1, m=m,
    )
    passive = tuple(
        TubePath((x / 1000, 0, -length / 2000), (0, 0, 1))
        .line(length / 1000, 12 * level).tube(radius, m=m)
        for i, (x, length) in enumerate(zip(positions, lengths, strict=True)) if i != 1
    )
    if mounted:
        boom = TubePath((-0.010, 0.040, 0), (1, 0, 0)).line(3, 100 * level)
        mast = TubePath((1.5, 0.068, -0.800), (0, 0, 1)).line(0.900, 30 * level)
        passive += (boom.tube(0.006, m=m), mast.tube(0.008, m=m))
    return port, passive


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--refine", action="store_true", help="use level=m=2 and orders 10/7")
    args = cli.parse_args()
    torch.set_num_threads(1)
    level, order, mutual_order = (2, 10, 7) if args.refine else (1, 8, 6)
    print("Free space, 50 ohms. Horizontal bearings from +x toward +y.")
    print("Front/rear compares 0° with the strongest rear bearing in 90°–270°.")
    print(f"Mesh level=m={level}, quadrature {order}/{mutual_order}.")
    for label, redesign in (("DK7ZB", False), ("Redesign", True)):
        for mounted in (False, True):
            port, passive = beam(redesign, mounted, level=level, m=level)
            print(f"\n{label}, {'floating boom and mast' if mounted else 'rods only'}")
            for mhz in (430, 435, 440):
                solution = solve(port, passive, frequency_hz=mhz * 1e6,
                                 order=order, mutual_order=mutual_order)
                current = mast_current_at_cut(solution.currents[-1]) if mounted else None
                result = summarize(solution, mast_current=current, power_order=32)
                front = result["gain_0_dbi"]
                rejection = front - result["rear_gain_dbi"]
                line = (f"{mhz} MHz | front/rear {rejection:.2f} dB at "
                        f"{result['rear_angle_deg']:.2f}° | forward realized gain "
                        f"{front:.2f} dBi | SWR {result['swr']:.2f}:1 "
                        f"| relative energy error {result['energy_error']:+.2%}")
                if mounted:
                    line += (f" | mast at z=-300 mm {abs(current):.4g} A peak "
                             f"at {result['mast_phase_deg']:.1f}°")
                print(line)


if __name__ == "__main__":
    main()
