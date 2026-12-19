"""Test both-end grading on a different doublet with a fixed set of exterior boxes."""

from argparse import ArgumentParser
from dataclasses import replace
from itertools import product
from math import sqrt

from experiments.galerkin import flux, meshes
from experiments.integration.study import LineControl

from .controls import collect, solve, write
from .passive import _grade

SITES = ((0.17, 0.17), (0.47, 0.47), (0.15, 0.08))


def doublet(mhz, factor, layout):
    sample = meshes.feeder(factor, spacing=0.075)
    wire = sample.model.wires
    left = replace(wire[0], b=(-11.5, *wire[0].b[1:]))
    right = replace(wire[1], b=(8.5, *wire[1].b[1:]))
    metal = replace(sample.model, f=mhz, wires=(left, right, *wire[2:]))
    model = metal
    if layout == "both":
        pieces = tuple(piece for w in metal.wires for piece in _grade(w, layout))
        model = replace(metal, wires=pieces)
    elif layout != "uniform":
        raise ValueError(layout)
    return metal, replace(sample, move=layout, model=model)


def measure(case):
    mhz, factor, layout = case
    metal, sample = doublet(*case)
    g, abc, read = solve(LineControl(), sample)
    accepted = 1e6 * read["accepted_w"]
    rows = []
    for upper, (x, z), (surface, field) in product((True, False), SITES, ((16, 12), (24, 18))):
        grid = flux.box(metal, upper, (x, sqrt(x * z), z), surface)
        outward = flux.outward(g, [abc], grid, field)[0]
        residual = outward - (0 if upper else accepted)
        rows.append(
            dict(
                frequency_mhz=mhz,
                segments=len(g.length),
                layout=layout,
                r_ohm=read["r_ohm"],
                x_ohm=read["x_ohm"],
                accepted_uW=accepted,
                global_uW=1e6 * read["radiated_w"] - accepted,
                end="upper" if upper else "drive",
                x_m=x,
                z_m=z,
                surface_order=surface,
                field_order=field,
                exterior_uW=outward,
                residual_uW=residual,
                residual_pct=100 * residual / accepted,
            )
        )
    return rows


def cases():
    return product((7.2, 14.15), (8, 4), ("uniform", "both"))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    write(collect(measure, cases(), parser.parse_args().jobs))
