"""Test an independent selection of arm and feeder cut locations by direct flux."""

import csv
from itertools import product
from math import sqrt
from pathlib import Path

from experiments.galerkin import flux, meshes
from experiments.integration.study import LineControl

from .controls import collect, solve, write
from .passive import HALVES, SPACINGS, fixture


def select(rows, spacing, segments, layout):
    """Worst of all 7 × 7 upper boxes predicted by the signed line work."""
    arm, line = {}, {}
    for row in rows:
        if (
            float(row["spacing_m"]),
            int(row["segments"]),
            row["layout"],
            int(row["order"]),
            row["end"],
        ) != (spacing, segments, layout, 20, "upper"):
            continue
        half = float(row["half_m"])
        if half in arm:
            raise ValueError("duplicate half-width")
        arm[half], line[half] = float(row["arms_uW"]), float(row["feeder_uW"])
    if set(arm) != set(HALVES):
        raise ValueError("missing power measurements")
    x, z = max(product(HALVES, repeat=2), key=lambda h: abs(arm[h[0]] + line[h[1]]))
    return x, z, arm[x] + line[z]


def measure(selection):
    spacing, layout, x, z, work = selection
    g, abc, read = solve(LineControl(), fixture(spacing, 4, layout))
    metal = meshes.feeder(1, spacing=spacing).model
    half = (x, sqrt(x * z), z)
    rows = []
    for surface, field in ((16, 12), (24, 18)):
        grid = flux.box(metal, True, half, surface)
        outward = flux.outward(g, [abc], grid, field)[0]
        rows.append(
            dict(
                spacing_m=spacing,
                segments=len(g.length),
                layout=layout,
                arm_m=x,
                feeder_m=z,
                surface_order=surface,
                field_order=field,
                accepted_uW=read["accepted_w"] * 1e6,
                line_uW=work,
                exterior_uW=outward,
                difference_uW=outward - work,
            )
        )
    return rows


def rows(path, jobs):
    with path.open() as stream:
        data = list(csv.DictReader(stream))
    cases = [(s, k, *select(data, s, 97, k)) for s, k in product(SPACINGS, ("uniform", "both"))]
    yield from collect(measure, cases, jobs)


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("passive", type=Path, help="CSV of signed work on the two sets of wires")
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    args = parser.parse_args()
    write(rows(args.passive, args.jobs))
