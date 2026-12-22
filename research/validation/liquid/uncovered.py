"""Zero-shell control. Antsolve above one lossy half-space in place of the tank."""

import argparse
import csv
from pathlib import Path
import sys

import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.kernels import somnec
from antsolve.solvers.problem import Conditions, Sampling, Voltage, Wires


def dipole(row, refine, table):
    """One continuous tube with a 2 mm impressed field on the middle interval."""
    mhz = float(row["MHz"])
    half = float(row["length_mm"]) / 2000
    height = float(row["axis_to_liquid_mm"]) / 1000
    radius = torch.tensor(0.0018, dtype=torch.float64)
    positions = tuple(
        torch.tensor([x, 0, height], dtype=torch.float64)
        for x in (-half, -0.001, 0.001, half)
    )
    metal = Wires(positions, ((0, 1), (1, 2), (2, 3)), (radius,) * 3)
    cuts = Sampling.from_counts((12, 1, 12), refine)
    eps, sigma = float(row["permittivity"]), float(row["conductivity_S_m"])
    conditions = Conditions(
        ground=Soil(eps, sigma),
        sommerfeld_table=table,
        jump_positions=(),
    )
    system = DefaultSolver().prepare(metal, cuts, mhz * 1e6, conditions=conditions)
    y = system.multiport((Voltage(1, 1),)).admittance_s[0, 0]
    if not torch.isfinite(y) or y.real <= 0:
        raise ValueError("invalid port admittance")
    return 1 / complex(y)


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
            table = somnec.generate(
                float(row["permittivity"]),
                float(row["conductivity_S_m"]),
                float(row["MHz"]),
            )
            for refine in (1, 2):
                z = dipole(row, refine, table)
                out.writerow([row["MHz"], row["liquid"], refine, z.real, z.imag])
                sys.stdout.flush()
                if args.smoke:
                    return


if __name__ == "__main__":
    main()
