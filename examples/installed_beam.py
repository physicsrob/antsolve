"""435 MHz Yagi with a floating boom and two positions of a floating mast.

All conductors are open-ended circular PEC shells in free space. The
driven rod is continuous across the 14 mm impressed-voltage span along
+z. The input reference is the span-averaged port at the rod centre.
"""

from argparse import ArgumentParser
from cmath import phase
from math import ceil, degrees, hypot, isfinite, pi, sqrt
from operator import index

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath, ring_current, round_dipole

VOLTAGE = 1.0  # V peak
MATCH_OHM = 50.0
AIR_IMPEDANCE_OHM = 376.73  # Surface solver far-field normalization.
AZIMUTH_DEG = (0, *range(90, 271, 3))
STOCK_MM = (360, 340, 310)
ROD_X_MM = (-140, 0, 140)
ROD_RADIUS_MM = 1
DRIVE_MM = 14
BOOM_HALF_MM = 210
BOOM_Y_MM = 40
BOOM_RADIUS_MM = 6
MAST_Y_MM = 68
MAST_RADIUS_MM = 8
MAST_BOTTOM_MM = -800
MAST_SAMPLE_MM = -300


def _mast_touches_boom(x, y, top):
    dx = max(abs(x) - BOOM_HALF_MM, 0)
    dz = max(MAST_BOTTOM_MM, -top, 0)
    if dx > MAST_RADIUS_MM or dz > BOOM_RADIUS_MM:
        return False
    # The closest points in the finite x and z extents give the widest y chords.
    return abs(y - BOOM_Y_MM) <= (
        sqrt(MAST_RADIUS_MM**2 - dx**2) + sqrt(BOOM_RADIUS_MM**2 - dz**2)
    )


def beam(*, boom=False, mast_x_mm=None, lengths_mm=STOCK_MM, level=1, m=1,
         mast_y_mm=None, mast_top_mm=100):
    """Build separate conductors with reflector, driven and director lengths in mm.

    The mast bottom stays at -800 mm. Its top must be above the -300 mm current cut.
    """
    level = index(level)
    if level < 1:
        raise ValueError("level must be a positive integer")
    lengths = tuple(map(float, lengths_mm))
    reflector_mm, driven_mm, director_mm = lengths
    if driven_mm <= DRIVE_MM or not all(isfinite(length) and length > 0 for length in lengths):
        raise ValueError(f"rod lengths must be finite and positive, with driven length > {DRIVE_MM} mm")

    if mast_x_mm is not None:
        mast_x_mm = float(mast_x_mm)
        if not isfinite(mast_x_mm):
            raise ValueError("mast x offset must be finite")
        mast_y_mm = MAST_Y_MM if mast_y_mm is None else float(mast_y_mm)
        mast_top_mm = float(mast_top_mm)
        if not isfinite(mast_y_mm):
            raise ValueError("mast y offset must be finite")
        if not isfinite(mast_top_mm) or mast_top_mm <= MAST_SAMPLE_MM:
            raise ValueError("mast top must be finite and above -300 mm")
        touches_rod = any(
            mast_top_mm >= -length / 2
            and hypot(mast_x_mm - x, mast_y_mm) <= MAST_RADIUS_MM + ROD_RADIUS_MM
            for x, length in zip(ROD_X_MM, lengths, strict=True)
        )
        if touches_rod or (boom and _mast_touches_boom(mast_x_mm, mast_y_mm, mast_top_mm)):
            raise ValueError("mast must have a positive gap to the rods and boom")

    # Keep panel counts fixed through ±1 mm errors, even on the longest stock rod.
    radius = ROD_RADIUS_MM / 1000
    rear, center, front = (x / 1000 for x in ROD_X_MM)
    driven = round_dipole(
        (center, 0, -driven_mm / 2000), (center, 0, driven_mm / 2000),
        radius=radius, span=DRIVE_MM / 1000,
        arm=max(6, ceil((driven_mm - DRIVE_MM) / 60)) * level, parts=2 * level, grading=1, m=m,
    )
    passive = tuple(
        TubePath((x, 0, -length / 2000), (0, 0, 1))
        .line(length / 1000, max(12, ceil(length / 31)) * level).tube(radius, m=m)
        for x, length in ((rear, reflector_mm), (front, director_mm))
    )
    if boom:
        half = BOOM_HALF_MM / 1000
        offset = TubePath((-half, BOOM_Y_MM / 1000, 0), (1, 0, 0)).line(2 * half, 14 * level)
        passive += (offset.tube(BOOM_RADIUS_MM / 1000, m=m),)
    if mast_x_mm is not None:
        height_mm = mast_top_mm - MAST_BOTTOM_MM
        mast = TubePath((mast_x_mm / 1000, mast_y_mm / 1000, MAST_BOTTOM_MM / 1000),
                        (0, 0, 1))
        passive += (mast.line(height_mm / 1000, ceil(height_mm / 30) * level)
                    .tube(MAST_RADIUS_MM / 1000, m=m),)
    return driven, passive


def solve(port, passive, *, frequency_hz=435e6, order=8, mutual_order=6):
    return DefaultSolver().solve_surfaces(
        port, passive_metals=passive, frequency_hz=frequency_hz,
        voltage=VOLTAGE, conductivity=None, ground=None,
        order=order, mutual_order=mutual_order,
    )


def directional_results(solution, rho, azimuth_deg=AZIMUTH_DEG):
    """Return realized gain in dBi at horizontal azimuths from +x toward +y."""
    azimuth = torch.as_tensor(azimuth_deg, dtype=torch.float64).deg2rad()
    directions = torch.stack((azimuth.cos(), azimuth.sin(), torch.zeros_like(azimuth)), dim=1)
    field = solution.far_field(directions)
    intensity = field.abs().square().sum(dim=1) / (2 * AIR_IMPEDANCE_OHM)
    realized = (4 * pi * intensity / solution.accepted_power) * (1 - rho**2)
    return 10 * realized.log10()


@torch.enable_grad()
def mast_sensitivity(mast_x_mm, *, lengths_mm=STOCK_MM, frequency_hz=435e6,
                     level=1, m=1, order=8, mutual_order=6):
    """Return 0° over 135° discrimination in dB and its x slope in dB/mm."""
    port, passive = beam(boom=True, mast_x_mm=float(mast_x_mm),
                         lengths_mm=lengths_mm, level=level, m=m)
    system = DefaultSolver().prepare_surfaces(
        port, passive_metals=passive, frequency_hz=frequency_hz,
        order=order, mutual_order=mutual_order,
    )
    dx_mm = torch.zeros((), dtype=torch.float64, device="cpu", requires_grad=True)
    zero = torch.zeros(3, dtype=torch.float64, device="cpu")
    shifts = (zero,) * len(passive) + (torch.stack((dx_mm / 1000, zero[1], zero[2])),)
    solution = system.solve(shifts=shifts, voltage=VOLTAGE)
    # The mismatch factor cancels between the two directions.
    wanted, other = directional_results(solution, 0, (0, 135))
    discrimination = wanted - other
    slope, = torch.autograd.grad(discrimination, dx_mm)
    return discrimination.item(), slope.item()


def _rear_maximum(solution, rho, samples):
    angles = AZIMUTH_DEG[1:]
    best = max(zip(samples, angles), key=lambda pair: pair[0])
    # Search edge intervals as well as brackets around sampled interior peaks.
    brackets = [(angles[0], angles[1]), (angles[-2], angles[-1])]
    brackets.extend(
        (angles[i - 1], angles[i + 1]) for i in range(1, len(angles) - 1)
        if samples[i] >= max(samples[i - 1], samples[i + 1])
        and samples[i] > min(samples[i - 1], samples[i + 1])
    )
    left, right = torch.tensor(brackets, dtype=torch.float64).T
    for _ in range(16):
        step = (right - left) / 3
        a, b = left + step, right - step
        ga, gb = directional_results(solution, rho, torch.cat((a, b))).chunk(2)
        left, right = torch.where(ga < gb, a, left), torch.where(ga < gb, right, b)
    mid = (left + right) / 2
    return max(best, *zip(directional_results(solution, rho, mid).tolist(), mid.tolist()),
               key=lambda pair: pair[0])


def mast_current_at_cut(body):
    """Return the floating mast's peak current phasor toward +z at z=-300 mm."""
    tube = body.surface
    z = MAST_SAMPLE_MM / 1000
    panel = tube.origin[:, 2].searchsorted(z, side="right") - 1
    fraction = (z - tube.origin[panel, 2]) / tube.length[panel]
    return ring_current(body, panel, fraction).item()


def pattern(solution, *, rear=True):
    """Return the match and two station gains, optionally searching the rear sector."""
    z = solution.impedance.item()
    if not isfinite(abs(z)) or z.real <= 0:
        raise ValueError("realized gain requires a finite impedance with positive resistance")
    rho = abs((z - MATCH_OHM) / (z + MATCH_OHM))
    angles = AZIMUTH_DEG if rear else (0, 135)
    gain = directional_results(solution, rho, angles).tolist()
    metrics = dict(swr=(1 + rho) / (1 - rho) if rho < 1 else float("inf"),
                   gain_0_dbi=gain[0], gain_135_dbi=gain[angles.index(135)])
    if rear:
        peak, angle = _rear_maximum(solution, rho, gain[1:])
        metrics.update(rear_gain_dbi=peak, rear_angle_deg=angle)
    return metrics


def summarize(solution, *, mast_current=None, power_order=16):
    """Include the power check and, when supplied, a +z mast current."""
    metrics = pattern(solution)
    accepted = solution.accepted_power.item()
    radiated = solution.radiated_power(order=power_order).item()
    return dict(
        **metrics, impedance_ohm=solution.impedance.item(),
        rear_at_edge=round(metrics["rear_angle_deg"], 2) in (AZIMUTH_DEG[1], AZIMUTH_DEG[-1]),
        mast_current_a=mast_current,
        mast_phase_deg=None if mast_current is None else degrees(phase(mast_current)),
        accepted_power_w=accepted, radiated_power_w=radiated,
        energy_error=(radiated - accepted) / accepted,
    )


def gain_line(result):
    edge = " (sector edge)" if result["rear_at_edge"] else ""
    return (f"Realized gain at wanted station (0°) {result['gain_0_dbi']:.2f} dBi, "
            f"at 135° {result['gain_135_dbi']:.2f} dBi, "
            f"rear maximum {result['rear_gain_dbi']:.2f} dBi "
            f"at {result['rear_angle_deg']:.2f}°{edge}")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--refine", action="store_true", help="use the reference mesh and quadrature")
    cli.add_argument("--mast-x-mm", type=float, help="run one boom and mast case at this x")
    cli.add_argument("--mast-y-mm", type=float,
                     help="mast centerline y (default 68 mm gives 14 mm gap over the boom)")
    cli.add_argument("--mast-top-mm", type=float, default=100,
                     help="mast top z (default 100 mm, bottom fixed at -800 mm)")
    args = cli.parse_args()
    torch.set_num_threads(1)
    level, order, mutual_order = (2, 10, 7) if args.refine else (1, 8, 6)
    cases = (
        ("rods only", False, None), ("with boom", True, None),
        ("mast x=-70 mm", True, -70), ("mast x=+70 mm", True, 70),
    )
    if args.mast_x_mm is not None:
        cases = ((f"mast x={args.mast_x_mm:+g} mm", True, args.mast_x_mm),)
    for label, boom, mast_x_mm in cases:
        port, metals = beam(boom=boom, mast_x_mm=mast_x_mm, level=level, m=level,
                            mast_y_mm=args.mast_y_mm, mast_top_mm=args.mast_top_mm)
        solution = solve(port, metals, order=order, mutual_order=mutual_order)
        current = None if mast_x_mm is None else mast_current_at_cut(solution.currents[-1])
        result = summarize(solution, mast_current=current)
        print(f"{label} | Z {result['impedance_ohm']:.4g} ohm | SWR {result['swr']:.3f}")
        print(f"  {gain_line(result)}")
        if result["mast_current_a"] is not None:
            print(f"  Mast current at z=-300 mm toward +z "
                  f"{abs(result['mast_current_a']):.4g} A peak at {result['mast_phase_deg']:.1f}°")
        print(f"  Radiated {result['radiated_power_w']:.4g} W / "
              f"accepted {result['accepted_power_w']:.4g} W "
              f"({result['energy_error']:+.2%} relative difference)")


if __name__ == "__main__":
    main()
