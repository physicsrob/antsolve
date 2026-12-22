"""Measure local power around both ends of a two-wire feeder in free space."""

from argparse import ArgumentParser
from itertools import product
from math import sqrt

import torch

from experiments.galerkin import flux, meshes
from experiments.solvers.validation import asymmetric
from experiments.solvers.validation.controls import collect, write
from antsolve import DefaultSolver
from antsolve.solvers.problem import Sampling, Voltage, Wires
from .band import sphere_w


def cases():
    return product(("50mm", "100mm", "unequal"), (1, 2, 4, 8))


def layouts():
    for label, factor in cases():
        for mhz in ((7.2, 14.15) if label == "unequal" else (7.1,)):
            yield label, factor, mhz


def model(label, factor, mhz):
    if label == "unequal":
        return asymmetric.doublet(mhz, factor, "uniform")[0]
    return meshes.feeder(factor, spacing={"50mm": 0.05, "100mm": 0.1}[label]).model


def solve(m):
    metal = Wires.from_model(m)
    sampling = Sampling.from_counts(tuple(w.n for w in m.wires), 1)
    system = DefaultSolver().prepare(metal, sampling, m.f * 1e6)
    return system.excite((Voltage(4, 1),))


@torch.no_grad()
def measure(case):
    label, factor, mhz = case
    m = model(*case)
    result = solve(m)
    y = result.port_currents_a.item()
    accepted = 0.5e6 * y.real
    total = 1e6 * sphere_w(result, 32)
    rows = []
    # Keep the faces fixed in metres. Thin-wire E and H are integrated
    # independently with the physical conductor disks removed from each face.
    sites = (*asymmetric.SITES, (0.5, 0.5)) if label == "50mm" else asymmetric.SITES
    for upper, (x, z), (surface, field) in product((True, False), sites, ((16, 12), (24, 18))):
        grid = flux.box(m, upper, (x, sqrt(x * z), z), surface)
        out = flux.outward(result._geometry, [result._abc], grid, field)[0]
        expected = 0 if upper else accepted
        rows.append(
            dict(
                case=label,
                mhz=mhz,
                segments=m.n,
                cells=len(result._geometry.length),
                r_ohm=(1 / y).real,
                x_ohm=(1 / y).imag,
                accepted_uW=accepted,
                global_pct=100 * (total / accepted - 1),
                end="bend" if upper else "drive",
                x_m=x,
                z_m=z,
                surface_order=surface,
                field_order=field,
                outward_uW=out,
                residual_pct=100 * (out - expected) / accepted,
            )
        )
    return rows


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    write(collect(measure, layouts(), p.parse_args().jobs))
