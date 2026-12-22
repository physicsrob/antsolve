"""Broadside dipole and two-antenna experiment from Hertel Section 7.2.6."""

from argparse import ArgumentParser
import csv
import math
import sys

import torch

from antsolve import DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.solvers.problem import Conditions, Sampling, Voltage as Port, Wires
from research.validation.nbs.replay import transmission

D = 1.19
RADIUS = 0.0005
GAP = 0.008
ARM = 0.0714
PIN = 0.0032
Z0 = 100


def points(y, pins):
    x = GAP / 2
    arm = [(x, y, 0.0)]
    if pins:
        arm.append((x, y, PIN))
    arm.append((x + ARM, y, PIN if pins else 0.0))
    return [(-x, y, z) for x, y, z in reversed(arm)] + arm


def isolated(pins, factor, mhz):
    pts = [Point(*pos) for pos in points(0.0, pins)]
    i = len(pts) // 2
    metal = {
        "left": wire(*pts[:i], radius=RADIUS),
        "right": wire(*pts[i:], radius=RADIUS),
    }
    feed = Voltage(pts[i - 1], pts[i], radius=RADIUS)
    mesh = mesh_for(metal, feed, max_length_m=0.0041)
    result = DefaultSolver().solve(
        metal, feed, frequency_hz=mhz * 1e6, mesh=mesh, subdivisions=factor
    )
    z = complex(result.impedance_ohm)
    g = result.gain(azimuth_deg=90, elevation_deg=[0, 90])
    accepted = 1 - abs((z - Z0) / (z + Z0)) ** 2
    return z, float(g[0]), float(g[1]), float(g[0]) * accepted


def pair(factor, mhz):
    def tensor(data):
        return torch.tensor(data, dtype=torch.float64)

    positions = tuple(tensor(p) for y in (0.0, D) for p in points(y, True))
    ends = tuple((j, j + 1) for j in range(11) if j != 5)
    metals = Wires(positions, ends, (tensor(RADIUS),) * len(ends))
    cuts = Sampling.from_counts((18, 1, 2, 1, 18) * 2, factor)
    system = DefaultSolver().prepare(metals, cuts, mhz * 1e6, conditions=Conditions())
    y = system.multiport((Port(2, 1), Port(7, 1))).admittance_s
    attenuation, asymmetry = transmission(y)
    gain = 4 * math.pi * D * mhz * 1e6 / 299792458 * 10 ** (-attenuation / 20)
    return gain, asymmetry


@torch.no_grad()
def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "MHz pins factor R_ohm X_ohm G_y G_z Gr_y Gr_pair S_asymmetry".split()
    )
    for mhz in (950,) if args.smoke else range(500, 3751, 50):
        for pins, factor in [(True, 1), (True, 2), (False, 1)]:
            z, g, gz, gr = isolated(pins, factor, mhz)
            inferred = pair(factor, mhz) if pins else ("", "")
            writer.writerow(
                [mhz, int(pins), factor, z.real, z.imag, g, gz, gr, *inferred]
            )
            sys.stdout.flush()


if __name__ == "__main__":
    main()
