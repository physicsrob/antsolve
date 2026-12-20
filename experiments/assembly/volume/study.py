"""Four configurations and a direct-scattering control for each two-block grid."""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path
import resource
import time

import numpy as np

from ...physics.joint.interpolate import SIDE
from ...physics.plate.model import assemble
from ...physics.volume.vie import Cube
from .check import CENTERS, EPS, validate
from .green import Pair
from .system import SLOPES, Metal, Samples, System


@dataclass(frozen=True)
class Grid:
    axial: int
    around: int
    sheet: int
    cells: int = 24
    cheb: int = 10
    field: int = 8
    mutual: int = 4


def meshes(case):
    if case == "nominal":
        fine = Grid(52, 12, 20)
        metal = Grid(52, 8, 16)
    else:
        fine = Grid(96, 2, 24)
        metal = Grid(64, 1, 20)
    return {
        "fine": fine,
        "voxel": replace(fine, cells=16),
        "sample": replace(fine, cheb=9, field=7, mutual=5),
        "metal": metal,
    }


def columns(**values):
    return {
        name + suffix: x
        for name, z in values.items()
        for suffix, x in (("_re", z.real), ("_im", z.imag))
    }


def triple(prefix, data):
    return columns(**{prefix + name: z for name, z in zip("ZPQ", data, strict=True)})


def evaluate(samples, pair):
    system = System(samples, pair)
    state = system.solve()
    air = system.air()
    row = triple("air_", air) | triple("d", system.observations(state) - air)
    row.update(system.powers(state))
    residual = state.residual
    for name in SLOPES:
        tangent, moved = system.derivative(state, name)
        row.update(triple(name, system.observations(tangent, base=state, moving=moved)))
        residual = max(residual, tangent.residual)
    for tag, eps, omit in (
        ("A_", (EPS[0], 1), False),
        ("B_", (1, EPS[1]), False),
        ("omit_", EPS, True),
    ):
        control = System(samples, pair, eps, omit=omit)
        trial = control.solve()
        row.update(triple(tag, control.observations(trial)))
        residual = max(residual, trial.residual)
    return row | {"residual": residual}


@lru_cache(maxsize=1)
def metal(case, axial, around, sheet):
    if case == "nominal":
        if axial % 26:
            raise ValueError("the faceted tube uses multiples of 26 axial intervals")
        return Metal(assemble(level=axial // 26, around=around, plate=sheet, order=12))
    from .circular import Circular

    return Circular(axial, around, sheet)


@lru_cache(maxsize=1)
def sampled(case, axial, around, sheet, cheb, field):
    conductor = metal(case, axial, around, sheet)
    return Samples.compute(conductor, CENTERS[case], cheb, field)


@lru_cache(maxsize=2)
def cells(n, k):
    return Cube(n, SIDE, k)


@lru_cache(maxsize=3)
def pair_operator(case, n, k, order):
    return Pair(cells(n, k), np.array(CENTERS[case]), order)


def row(case, refinement, grid):
    settings = dict(case=case, refinement=refinement, **asdict(grid))
    for tag, position, eps in zip("AB", CENTERS[case], EPS, strict=True):
        settings.update(
            {tag + "_" + axis + "_m": x for axis, x in zip("xyz", position, strict=True)}
        )
        settings.update(columns(**{tag + "_eps": eps}))
    context = sampled(case, grid.axial, grid.around, grid.sheet, grid.cheb, grid.field)
    pair = pair_operator(case, grid.cells, context.metal.k, grid.mutual)
    settings["metal_dof"] = len(context.metal.v)
    return settings | evaluate(context, pair)


def run(case, out, controls):
    out.parent.mkdir(exist_ok=True, parents=True)
    with out.open("x", newline="") as stream:
        writer = None
        for name, grid in controls.items():
            print(case, name, "starting", flush=True)
            before = time.process_time()
            data = row(case, name, grid)
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=list(data), lineterminator="\n")
                writer.writeheader()
            writer.writerow(data)
            stream.flush()
            validate(data)
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            print(
                case,
                name,
                "CPU seconds",
                round(time.process_time() - before, 2),
                "peak RSS",
                peak,
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=tuple(CENTERS))
    parser.add_argument("out", type=Path, help="a new CSV path")
    parser.add_argument(
        "--grid", choices=("fine", "voxel", "metal", "sample", "pilot", "all"), default="all"
    )
    args = parser.parse_args()
    controls = meshes(args.case)
    if args.grid == "pilot":
        pilot = Grid(26, 4, 8, 8, 6, 6, 5) if args.case == "nominal" else Grid(24, 1, 8, 8, 6, 6, 5)
        controls = {"pilot": pilot}
    elif args.grid != "all":
        controls = {args.grid: controls[args.grid]}
    run(args.case, args.out, controls)
