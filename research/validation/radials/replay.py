"""Sensitivity of a 7.2 MHz vertical to raising its four radials, per QEX 2009."""

import argparse
import csv
import sys

import torch

from antsolve.design import Point, Soil, Voltage, mesh_for, solve, wire

# Severns, Part 3, Table 1, only the four elevated radials from segment one.
OBS = {6: 43 + 6.4j, 12: 40.6 + 0.08j, 48: 34.8 - 9.7j}
FOOT = 0.3048


@torch.no_grad()
def predict(
    height, *, radial_ft=33, diameter_in=1, gap_m=0.10, ground=(30, 0.015), refine=1
):
    z = height * FOOT / 12
    base, pin = Point(0, 0, z), Point(0, 0, z + gap_m)
    length = radial_ft * FOOT
    radius = diameter_in * FOOT / 24
    metal = {"vertical": wire(pin, Point(0, 0, z + 33.5 * FOOT), radius=radius)}
    for i, (x, y) in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1))):
        metal[f"radial_{i}"] = wire(
            base, Point(x * length, y * length, z), radius=0.000512
        )
    source = Voltage(base, pin, radius=radius)
    mesh = mesh_for(metal, source, max_length_m=0.65)
    result = solve(
        metal,
        source,
        mesh=mesh,
        frequency_hz=7.2e6,
        subdivisions=refine,
        ground=Soil(*ground),
        ground_model="sommerfeld",
    )
    return complex(result.impedance_ohm)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--height-in", type=int, choices=OBS)
    args = parser.parse_args()
    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("case", "height_in", "R_ohm", "X_ohm", "read_R_ohm", "read_X_ohm"))
    for case, kwargs in (
        ("nominal", {}),
        ("double", dict(refine=2)),
        ("longer_radials", dict(radial_ft=33.5)),
        ("shorter_span", dict(gap_m=0.05)),
        ("smaller_tube", dict(diameter_in=0.75)),
        ("other_soil", dict(ground=(13, 0.005))),
    ):
        for h, reading in OBS.items():
            if args.height_in is not None and h != args.height_in:
                continue
            z = predict(h, **kwargs)
            writer.writerow(
                [case, h, f"{z.real:.6f}", f"{z.imag:.6f}", reading.real, reading.imag]
            )
            sys.stdout.flush()
            if args.smoke:
                return


if __name__ == "__main__":
    main()
