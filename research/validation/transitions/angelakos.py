"""The straight, foam-supported image line of Angelakos. See image-line.md."""

import argparse
import csv
from math import ceil, pi

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath, ring_current
from antsolve.solvers.joint.feeder import fit_current_waves, pair_currents

FREQUENCY = 750e6
WAVELENGTH = 0.400
RADIUS = 0.00317
HALF_GAP = 0.0098  # Distance from wire axis to image plane.
ZC = 215.4
LENGTHS = (2.2, 2.6, 3.0, pi, 3.3, 3.5, 3.8, 4.0)
VARIATIONS = {
    "nominal": {},
    "coarse": dict(mesh=0),
    "angular": dict(angular=3),
    "longer": dict(depth=0.600),
    "tight": dict(turn=1.1 * RADIUS),
    "wide": dict(turn=2.5 * RADIUS),
}


def cases():
    for length in LENGTHS:
        yield length, "nominal"
    for length in (2.2, pi, 4.0):
        for label in ("coarse", "angular"):
            yield length, label
    for label in ("longer", "tight", "wide"):
        yield pi, label


def port(length, *, turn=1.5 * RADIUS, depth=0.500, mesh=1, angular=2):
    """Reflect the wire in an ideal conducting plane through x=0."""
    h = length * WAVELENGTH / (2 * pi)
    arm = h - HALF_GAP - turn
    lower = 0.0046
    straight = depth - lower - turn - 0.050
    ends = 3 + mesh
    middle = round((16 + 6 * mesh) * straight / 0.390)
    side = ceil(arm / (0.050 - 0.015 * mesh))
    path = TubePath((-h, 0, 0), (1, 0, 0), first=(0, 1, 0))

    def leg():
        path.line(0.025, ends, grading=1.8)
        path.line(straight, middle)
        path.line(0.025, ends, grading=-1.8)

    path.line(arm / 2, side, grading=1.8)
    path.line(arm / 2, side, grading=-1.5)
    path.arc(turn, (0, 0, -1), ends)
    leg()
    path.arc(lower, (1, 0, 0), ends)
    path.line(2 * (HALF_GAP - lower), 4, drive=True)
    path.arc(lower, (0, 0, 1), ends)
    leg()
    path.arc(turn, (1, 0, 0), ends)
    path.line(arm / 2, side, grading=1.5)
    path.line(arm / 2, side, grading=-1.8)
    return path.port(radius=RADIUS, m=angular)


def peak(body, samples):
    """Largest magnitude on the straight part of the right arm."""
    panels = np.flatnonzero(body.surface.section >= 13)
    return abs(ring_current(body, panels[:, None], np.linspace(0, 1, samples))).max().item()


def solve(length, label):
    drive = port(length, **VARIATIONS[label])
    state = DefaultSolver().solve_surfaces(drive, frequency_hz=FREQUENCY, order=10)
    z = -np.linspace(0.100, 0.400, 61)
    pair = pair_currents(state, (0, 10), (0, 4), z, direction=(0, 0, 1))
    fitted = fit_current_waves(z, pair.differential, beta=state.k, plane_m=0.0)
    gamma = fitted.reflection.item()
    impedance = ZC * (1 + gamma) / (1 - gamma)
    windows = []
    for sub in (slice(0, 41), slice(20, 61)):
        fit = fit_current_waves(z[sub], pair.differential[sub], beta=state.k, plane_m=0.0)
        windows.append(abs(gamma - fit.reflection.item()))
    body = state.currents[0]
    current = peak(body, 65)
    wave_peak = (abs(fitted.incident) + abs(fitted.reflected)).item()
    return dict(
        kh=length,
        trial=label,
        panels=body.surface.panels,
        gamma_real=gamma.real,
        gamma_imag=gamma.imag,
        r_ohm=impedance.real,
        x_ohm=impedance.imag,
        fit=fitted.relative_residual.item(),
        window=max(windows),
        common=(pair.common.norm() / pair.differential.norm()).item(),
        accepted_w=state.accepted_power.item(),
        radiated_w=state.radiated_power(order=20).item(),
        arm_line_peak=current / wave_peak,
        peak_change=abs(current - peak(body, 33)) / wave_peak,
    )


def sweep(target):
    writer = None
    for length, label in cases():
        row = solve(length, label)
        if writer is None:
            writer = csv.DictWriter(target, list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        target.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    with open(args.output, "x", newline="") as destination:
        sweep(destination)
