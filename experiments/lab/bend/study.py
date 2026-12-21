"""Generate independent electrostatic bend controls with one numerical thread."""

import csv
from math import log
from pathlib import Path

import numpy as np

from experiments.physics.jacket import annulus

from .torus import Meridian
from .vacuum import potential

EPS = 2.3
GRIDS = {
    "coarse": (5, 4, 12),
    "radial": (10, 14, 96),
    "angular": (14, 9, 96),
    "exterior": (14, 14, 32),
    "reference": (14, 14, 96),
}


def save(name, rows):
    with Path(__file__).with_name(name + ".csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    results, checks, refinement = [], [], []
    for m in (1, 0):
        for R in (4, 8, 16, 32):
            for grid, options in GRIDS.items():
                problem = Meridian.build(R, m, *options)
                air, coat = problem.solve(1.0), problem.solve(EPS)
                summary = dict(
                    R=R,
                    m=m,
                    g_air=air["g"],
                    h_air=air["h"],
                    g_loaded=coat["g"],
                    h_loaded=coat["h"],
                    drop=air["g"] - coat["g"],
                )
                if grid != "reference":
                    refinement.append(dict(grid=grid, **summary))
                    continue
                straight = (
                    (annulus.bare(m / R) - annulus.sheet(m / R, 2, EPS))
                    if m
                    else (1 - 1 / EPS) * log(2)
                )
                results.append(dict(**summary, straight=straight))
                step = 1e-3
                fd = (problem.solve(EPS + step)["g"] - problem.solve(EPS - step)["g"]) / (2 * step)
                g48, h48 = potential(R, m, 48)
                g96, h96 = potential(R, m, 96)
                checks.append(
                    dict(
                        R=R,
                        m=m,
                        g48=g48,
                        h48=h48,
                        g96=g96,
                        h96=h96,
                        derivative=coat["derivative"],
                        centred=fd,
                        bound_h=coat["bound_h"],
                        min_exterior_eigenvalue=np.linalg.eigvalsh(problem.outside)[0],
                        **{
                            f"{key}_{state}": row[key]
                            for state, row in (("air", air), ("loaded", coat))
                            for key in (
                                "core",
                                "jacket",
                                "outside",
                                "h2",
                                "jump_a",
                                "jump_b",
                                "residual",
                            )
                        },
                    )
                )
    save("reference", results)
    save("checks", checks)
    save("refinement", refinement)


if __name__ == "__main__":
    main()
