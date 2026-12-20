"""Evaluate the two lossy placements or verify one fixed lossless design."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ...physics.joint.coupling import Metal
from ...physics.joint.evidence import complex_columns
from ...physics.joint.interpolate import CENTER, SIDE
from ...physics.plate.model import assemble
from ...physics.volume.vie import Cube
from .volume import Context, VolumeSystem

RESERVED = (-0.070, -0.045, -0.170)


@dataclass(frozen=True)
class Grid:
    around: int
    sheet: int
    cells: tuple[int, ...]
    cheb: int
    field: int
    level: int = 2


GRIDS = {
    "fine": Grid(12, 20, (24, 16), 10, 8),
    "metal": Grid(8, 16, (24,), 10, 8),
    "sample": Grid(12, 20, (24,), 9, 7),
}


def columns(prefix, values):
    return {prefix + label: z for label, z in zip(("Z", "P", "Q"), values, strict=True)}


def evaluate(system):
    base = system.solve()
    x = system.derivative(base, motion=True)
    eps = system.derivative(base, motion=False)
    air = system.air()
    delta = system.observables(base) - air
    gradients = []
    for deriv, motion in ((x, True), (eps, False)):
        gradients.append(system.observables(deriv, base=base, motion=motion))
    # Check the impedance derivative independently via the unconjugated
    # reaction between the transmit state and the change in its source.
    rx = -2 * np.sum(base.moment * system.incident(base.current, motion=True))
    re = -system.alpha * np.sum(base.field**2)
    z = 1 / (system.metal.v @ base.current)
    np.testing.assert_allclose(np.array([rx, re]) * z**2, np.array(gradients)[:, 0], rtol=1e-8)
    return dict(
        **complex_columns(
            **columns("air_", air),
            **columns("d", delta),
            **columns("dx_", gradients[0]),
            **columns("deps_", gradients[1]),
        ),
        **system.powers(base),
        residual=max(base.residual, x.residual, eps.residual),
    )


def rows(grid_name, design_mm=None):
    g = GRIDS[grid_name]
    if design_mm is None:
        cases = {"nominal": CENTER, "reserved": RESERVED}
        chi = 1 - 0.2j
    else:
        if not 0 <= design_mm <= 10:
            raise ValueError("design displacement must be between zero and ten millimetres")
        cases = {"design": np.add(CENTER, [design_mm * 1e-3, 0.0, 0.0])}
        chi = 1.0
    metal = Metal(assemble(level=g.level, around=g.around, plate=g.sheet, order=12))
    cubes = [Cube(n, SIDE, metal.k) for n in g.cells]
    print("Metal ready", grid_name, len(metal.v), flush=True)
    for name, center in cases.items():
        ctx = Context.sample(metal, center, order=g.cheb, field_order=g.field)
        for cube in cubes:
            tag = "voxel" if cube.n != g.cells[0] else grid_name
            print("Evaluating", name, tag, flush=True)
            system = VolumeSystem(ctx, cube, center, chi)
            yield dict(
                case=name,
                refinement=tag,
                x_m=center[0],
                y_m=center[1],
                z_m=center[2],
                eps_re=1 + chi.real,
                eps_im=chi.imag,
                level=g.level,
                around=g.around,
                sheet=g.sheet,
                cheb=g.cheb,
                field=g.field,
                cells=cube.n,
                **evaluate(system),
            )
            del system
        del ctx


def run():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("grid", choices=tuple(GRIDS))
    cli.add_argument("out", type=Path)
    cli.add_argument("--design-mm", type=float)
    args = cli.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = None
        for row in rows(args.grid, args.design_mm):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()


if __name__ == "__main__":
    run()
