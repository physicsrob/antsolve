"""Compare direct and offset ladder lines beside a floating tube at 7.1 MHz."""

from argparse import ArgumentParser
from math import atan, cos, hypot, isfinite, sin

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint.feeder import pair_currents

if __package__:
    from .feeder_clearance import SPACING, doublet, support
else:
    from feeder_clearance import SPACING, doublet, support


PIPE_GAP = 0.050
OFFSET = 0.30
CUT_Z = 8.0
REFINED = dict(level=2, wire_order=2, support_order=2, support_panels=40,
               order=10, mutual_order=7)


def _check_offset(offset):
    if not 0 < abs(offset) < 2:
        raise ValueError("offset magnitude must be greater than 0 and less than 2 m")
    # TubePath.arc needs a resolvable change in tangent.
    if abs(offset) <= 64 * np.finfo(float).eps:
        raise ValueError("offset is too small to resolve the bends")


def _routed_doublet(offset, level, m):
    _check_offset(offset)
    rise = 2.0
    angle = 2 * atan(offset / rise)
    radius = (rise**2 + offset**2) / (4 * abs(offset))

    def leg(path, sign):
        # The tilt stays below 90°, so each leg is monotonic in z.
        # The legs stay in separate y planes 50 mm apart.
        vertical = (0, 0, sign)
        path.line(1.3, 2 * level)
        path.arc(radius, (sin(angle), 0, sign * cos(angle)), 3 * level)
        path.arc(radius, vertical, 3 * level)
        path.line(6, 6 * level)
        path.arc(radius, (-sin(angle), 0, sign * cos(angle)), 3 * level)
        path.arc(radius, vertical, 3 * level)
        path.line(1.3, 2 * level)

    return doublet(level, m=m, draw_leg=leg)


def build_case(*, routed=False, installed=False, offset=OFFSET, level=1,
               wire_order=1, support_order=1, support_panels=24):
    """Return the driven port and tuple of floating conductors, in metres."""
    port = _routed_doublet(offset, level, wire_order) if routed else doublet(level, m=wire_order)
    metals = (support(PIPE_GAP, m=support_order, panels=support_panels),) if installed else ()
    return port, metals


def _cut_legs(wire):
    """Select one straight section on each leg, with the pipe side first."""
    start = wire.origin[:, 2]
    end = start + wire.length * wire.tangent[:, 2]
    tol = 128 * np.finfo(float).eps * max(abs(CUT_Z), abs(start).max(), abs(end).max())
    spans_cut = (np.minimum(start, end) - tol <= CUT_Z) & (
        CUT_Z <= np.maximum(start, end) + tol
    )
    straight = ~wire.curvature.any(axis=1)
    legs = []
    for sign in (1, -1):
        vertical = np.linalg.norm(wire.tangent - (0, 0, sign), axis=1) < 1e-12
        sections = np.unique(wire.section[spans_cut & straight & vertical])
        if len(sections) != 1:
            raise ValueError(f"expected one straight section at z={CUT_Z:g} m for direction {sign:+d}")
        legs.append((0, int(sections[0])))
    return legs


def solve_case(*, routed=False, installed=False, offset=OFFSET, level=1,
               wire_order=1, support_order=1, support_panels=24, order=8, mutual_order=6):
    """Return the free-space PEC solution and paired peak currents at z=8 m."""
    port, metals = build_case(
        routed=routed, installed=installed, offset=offset, level=level,
        wire_order=wire_order, support_order=support_order, support_panels=support_panels,
    )
    legs = _cut_legs(port.surface)
    solution = DefaultSolver().prepare_surfaces(
        port, frequency_hz=7.1e6, passive_metals=metals, order=order, mutual_order=mutual_order,
    ).solve()
    return solution, pair_currents(solution, *legs, [CUT_Z], direction=(0, 0, 1))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--offset", type=float, default=OFFSET, help="signed plateau x offset in metres")
    cli.add_argument("--quick", action="store_true", help="use the coarse comparison mesh")
    args = cli.parse_args()
    offset = args.offset
    settings = {} if args.quick else REFINED
    try:
        _check_offset(offset)
    except ValueError as error:
        cli.error(str(error))
    torch.set_num_threads(1)

    direct, metals = build_case(installed=True)
    routed, _ = build_case(routed=True, offset=offset)
    pipe = metals[0]
    added = (routed.surface.length.sum() - direct.surface.length.sum()) / 2
    # All wire surface points lie at y <= SPACING/2 + wire radius, including
    # on the arcs. The pipe's nearest y is attained opposite a zero-offset
    # straight at z=2.5 m, so the bound is the actual minimum for both routes.
    minimum = pipe.origin[0, 1] - pipe.a - (SPACING / 2 + routed.surface.a)
    plateau = hypot(offset, pipe.origin[0, 1] - SPACING / 2) - pipe.a - routed.surface.a
    print(f"Minimum surface clearance {minimum * 1000:.3f} mm on either route")
    print(f"Offset clearance at z=8 m  {plateau * 1000:.3f} mm")
    print(f"Added line length          {added:.6f} m per leg")

    installed_z = []
    for is_routed, name in ((False, "Direct"), (True, "Offset")):
        impedances = []
        for installed, condition in ((False, "bare"), (True, "installed")):
            solution, pair = solve_case(routed=is_routed, installed=installed, offset=offset,
                                        **settings)
            z = solution.impedance.item()
            impedances.append(z)
            print(f"{name} {condition}  {z:.6f} Ω")
            common, differential = pair.common.item(), pair.differential.item()
            print(f"  z=8 m toward arms  Ic={common:.6g} A  Id={differential:.6g} A")
            if abs(differential) > 0 and isfinite(abs(differential)) and isfinite(abs(common)):
                print(f"  |Ic/Id| = {abs(common) / abs(differential):.6g}")
        bare, loaded = impedances
        delta = loaded - bare
        print(f"{name} pipe change (installed minus bare)  {delta:.6f} Ω  ({abs(delta) / abs(bare):.6%} of |Z_bare|)")
        installed_z.append(loaded)
    print(f"Installed impedance difference (offset minus direct)  {installed_z[1] - installed_z[0]:.6f} Ω")


if __name__ == "__main__":
    main()
