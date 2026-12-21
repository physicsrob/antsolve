"""Zero-shell control. Modern above one lossy half-space in place of the tank."""

import argparse
import csv
from pathlib import Path
import sys

import torch

from necneo import Modern
from necneo.design import Point, Soil, Voltage, mesh_for, wire


def dipole(row, refine):
    length = float(row["length_mm"]) / 1000
    height = float(row["axis_to_liquid_mm"]) / 1000
    half = length / 2
    ends = [Point(x, 0, height) for x in (-half, -0.001, 0.001, half)]
    metal = {
        "left": wire(*ends[:2], radius=0.0018),
        "right": wire(*ends[2:], radius=0.0018),
    }
    source = Voltage(ends[1], ends[2], radius=0.0018)
    mesh = mesh_for(metal, source, max_length_m=length / 24)
    result = Modern().solve(
        metal,
        source,
        mesh=mesh,
        frequency_hz=float(row["MHz"]) * 1e6,
        subdivisions=refine,
        ground=Soil(float(row["permittivity"]), float(row["conductivity_S_m"])),
        ground_model="sommerfeld",
    )
    return complex(result.impedance_ohm)


@torch.no_grad()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["MHz", "liquid", "refine", "R_ohm", "X_ohm"])
    with Path(__file__).with_name("measurements.csv").open() as src:
        for row in csv.DictReader(src):
            for refine in (1, 2):
                z = dipole(row, refine)
                out.writerow([row["MHz"], row["liquid"], refine, z.real, z.imag])
                sys.stdout.flush()
                if args.smoke:
                    return


if __name__ == "__main__":
    main()
