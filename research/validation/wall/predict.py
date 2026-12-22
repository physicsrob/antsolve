"""Calibrated dipoles with the wall present and removed. All lengths in SI inside solve."""

import argparse
import csv
from pathlib import Path
import sys

import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import round_dipole

HERE = Path(__file__).resolve().parent


def solve(row, wall, fine, m):
    substrate = Soil(float(row["permittivity"]), float(row["conductivity_S_m"]))
    medium = substrate
    if wall:
        from antsolve.solvers.joint import GroundLayer, LayeredGround

        medium = LayeredGround((GroundLayer(wall * 1e-3, 3.7),), substrate)
    z = (float(row["axis_to_liquid_mm"]) - wall) * 1e-3
    a = float(row["length_mm"]) * 5e-4
    port = round_dipole(
        (-a, 0, z),
        (a, 0, z),
        radius=0.0018,
        span=0.002,
        m=m,
        arm=24 if fine else 12,
        parts=4 if fine else 2,
    )
    answer = DefaultSolver().solve_surfaces(
        port,
        frequency_hz=float(row["MHz"]) * 1e6,
        ground=medium,
        order=12 if fine else 10,
        ground_order=12 if fine else 9,
    )
    value = answer.impedance.item()
    flux = answer.power_split(order=16 if fine else 12)
    return (
        row["MHz"],
        row["liquid"],
        wall,
        port.surface.panels,
        m,
        value.real,
        value.imag,
        answer.accepted_power.item(),
        flux.radiated.item(),
        flux.ground_propagating.item(),
        flux.ground_evanescent.item(),
    )


@torch.no_grad()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true", help="First serial and recipe only")
    parser.add_argument("--wall", type=int, choices=(0, 2), default=2)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "MHz liquid wall_mm panels m R_ohm X_ohm accepted_W sky_W propagating_W evanescent_W".split()
    )
    with (HERE.parent / "liquid/measurements.csv").open() as src:
        for row in csv.DictReader(src):
            for m, fine in ((0, True), (2, False), (2, True), (1, True)):
                if m == 1 and not args.wall:
                    continue
                out.writerow(solve(row, args.wall, fine, m))
                sys.stdout.flush()
            if args.smoke:
                break


if __name__ == "__main__":
    main()
