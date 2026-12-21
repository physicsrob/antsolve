"""Regenerate small evidence tables for the two facing energy bounds."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import linalg

from .control import air, uniform
from .variational import Mesh, Sleeve, bounds, calibrated

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "physics/jacket/transition.csv"
OUTER = 1.85 / 0.315
EPS = 2.3
LEFT = Sleeve(-np.inf, 0.0, OUTER, EPS)
FULL = Sleeve(-np.inf, np.inf, OUTER, EPS)


def comparison(h, mode, cuts):
    knots = [-h, 0, h]
    mesh = Mesh.build(knots, [LEFT], cuts=cuts)
    a, c = uniform(h, mode, OUTER, EPS)
    row = dict(h=h, mode=mode, cuts=cuts, air_spectral=a, coated_spectral=c)
    for name, sleeves in (("air", []), ("coated", [FULL]), ("step", [LEFT])):
        pair = bounds(mesh, sleeves, mode=mode)
        row[name + "_low"] = pair.lower.item()
        row[name + "_high"] = pair.upper.item()
    row.update(potentials=pair.potentials, fluxes=pair.fluxes)
    return row


def controls():
    with PREVIOUS.open() as f:
        for previous in csv.DictReader(f):
            h = float(previous["h_over_a"])
            yield comparison(h, 0, 64)


def angular():
    for h in (0.05, 2.0):
        for mode in (0, 1, 4):
            yield comparison(h, mode, 12)


def moving():
    h = 0.5
    pieces = [Sleeve(-np.inf, edge, OUTER, EPS) for edge in (-0.5, -0.25, 0.0, 0.25, 0.5)]
    mesh = Mesh.build([-h, 0, h], pieces, cuts=32)
    bare = air(mesh.knots)
    empty = bounds(mesh, [])
    for s in pieces:
        loaded = bounds(mesh, [s])
        estimate, error = calibrated(bare, empty, loaded)
        yield dict(
            edge=s.end,
            air=bare.item(),
            low=loaded.lower.item(),
            high=loaded.upper.item(),
            estimate=estimate.item(),
            relative_bound=error,
        )


def matrices():
    # The left sleeve gets thinner and changes permittivity at z = -a/2.
    # Both pieces terminate at a finite, specified axial coordinate.
    pieces = [Sleeve(-1.5, -0.5, 2, 4), Sleeve(-0.5, 0, 1.5, 2.3)]
    g = 2.0 / 4 ** np.arange(7)
    for kind, knots in (("uniform", np.linspace(-2, 2, 17)), ("graded", np.r_[-g, 0, g[::-1]])):
        bare = air(knots)
        change = linalg.eigvalsh(air(knots, order=96), bare) - 1
        for cuts, far in ((8, 32), (32, 32), (32, 64)):
            mesh = Mesh.build(knots, pieces, cuts=cuts, far=far)
            empty = bounds(mesh, [])
            loaded = bounds(mesh, pieces)
            estimate, error = calibrated(bare, empty, loaded)
            ratio = linalg.eigvalsh(estimate, bare)
            yield dict(
                kind=kind,
                cuts=cuts,
                far=far,
                currents=len(knots) - 2,
                potentials=loaded.potentials,
                fluxes=loaded.fluxes,
                air_quadrature=max(abs(change)),
                air_above=linalg.eigvalsh(bare, empty.lower)[0] - 1,
                air_below=linalg.eigvalsh(empty.upper, bare)[0] - 1,
                air_gap=empty.gap,
                gap=loaded.gap,
                low_ratio=ratio[0],
                high_ratio=ratio[-1],
                least_energy=linalg.eigvalsh(estimate)[0],
                relative_bound=error,
            )


GROUPS = dict(controls=controls, moving=moving, angular=angular, matrices=matrices)


def write(group):
    path = HERE / (group + ".csv")
    with path.open("w", newline="") as f:
        for i, row in enumerate(GROUPS[group]()):
            if i == 0:
                writer = csv.DictWriter(f, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(group, i + 1, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tables", choices=GROUPS, nargs="+")
    for g in cli.parse_args().tables:
        write(g)
