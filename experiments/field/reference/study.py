"""Prescribed 7.1 MHz doublet, passive support and homogeneous soil."""

import argparse
from dataclasses import replace
from pathlib import Path
from time import process_time

from experiments.assembly.wirecheck.cylinders import FINE
from experiments.assembly.wirecheck.doublet import COARSE, ROD
from experiments.assembly.wirecheck.system import Doublet
from experiments.assembly.wirecheck.tables import read, save
from experiments.physics.coupled import pair

from . import dyad, matrix, projection, radiation
from .solve import Model

WIRE = Doublet(level=3)
VARY = {
    "projection_axial": (projection.Rule(order=8), dyad.Rule()),
    "projection_angular": (projection.Rule(around=6), dyad.Rule()),
    "earth_spectrum": (projection.Rule(), dyad.Rule(radial=12, tail=30)),
    "earth_table": (projection.Rule(), dyad.Rule(height=64, ratio=26)),
}
POWER_LOW = radiation.Rule(radial=10, around=24, tail=30)


def pair_rows(model, grid):
    yield model.record(grid, model.bare())
    yield model.record(grid, model.loaded())


def core(soil, lift, directory):
    geometry = matrix.Geometry.make(WIRE, ROD, lift)
    g = matrix.Ground(geometry) if soil else None
    projected = g.project(geometry) if soil else None
    model = Model(WIRE, geometry, g, projected, directory)
    bare, loaded = model.bare(), model.loaded()
    control = model.record("fine", bare)
    yield control
    yield model.record("fine", loaded)
    for result in (bare, loaded):
        yield model.record("power_spectrum", result, rule=POWER_LOW)
        yield model.record("power_surface", result, physical=True)
    for name, rod, rule in (
        ("support_axial", replace(ROD, axial=40), FINE),
        ("support_angular", replace(ROD, angular=2), FINE),
        ("support_quadrature", ROD, pair.Rule()),
    ):
        # Only the support changes in these controls, so the paired
        # unloaded solution and its radiation are identical.
        yield control | {"grid": name}
        yield model.record(name, model.loaded(rod, rule), rod=rod)
    del model, bare, loaded
    mutual = Model(WIRE, geometry, g, projected, directory, mutual=COARSE)
    yield control | {"grid": "mutual"}
    yield mutual.record("mutual", mutual.loaded())
    del mutual
    for name, wire, m in (
        ("wire_angular", WIRE, 1),
        ("wire_quadrature", replace(WIRE, order=8), 2),
    ):
        model = Model(wire, geometry, g, projected, directory, angular=m)
        yield from pair_rows(model, name)
        del model
    del projected, geometry
    wire = replace(WIRE, level=2)
    geometry = matrix.Geometry.make(wire, ROD, lift)
    projected = g.project(geometry) if soil else None
    yield from pair_rows(Model(wire, geometry, g, projected, directory), "wire_axial")


def reflected(name, lift, directory):
    current_rule, dyad_rule = VARY[name]
    geometry = matrix.Geometry.make(WIRE, ROD, lift, current_rule)
    ground = matrix.Ground(geometry, dyad_rule)
    projected = ground.project(geometry)
    yield from pair_rows(Model(WIRE, geometry, ground, projected, directory), name)


def generate(name, lift, directory):
    if name == "free":
        return core(False, lift, directory)
    if name == "core":
        return core(True, lift, directory)
    return reflected(name, lift, directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--lifted", action="store_true")
    parser.add_argument("--part", choices=("free", "core", *VARY, "join"))
    args = parser.parse_args()
    if args.lifted and args.part == "free":
        parser.error("the free-space control uses the nominal coordinates")
    lift = 1.25 if args.lifted else 0.0
    label = "lifted" if args.lifted else "nominal"
    stages = ["core", *VARY]
    if not args.lifted:
        stages.insert(0, "free")
    start = process_time()

    def partial(stage):
        return args.directory / f"{label}-{stage}.csv"

    if args.part != "join":
        for stage in stages if args.part is None else [args.part]:
            records = []
            for row in generate(stage, lift, args.cache):
                records.append(row)
                save(partial(stage), records)
                print(
                    label,
                    stage,
                    row["grid"],
                    row["support"],
                    round(process_time() - start, 2),
                    "CPU s",
                    flush=True,
                )
    if args.part in (None, "join"):
        rows = [r for stage in stages for r in read(partial(stage))]
        save(args.directory / f"{label}.csv", rows)


if __name__ == "__main__":
    main()
