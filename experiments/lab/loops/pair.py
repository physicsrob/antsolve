"""Recompute the two-block observables with the separate static-limit projection."""

import csv
from pathlib import Path
import sys
from unittest.mock import patch

import torch
from antsolve.solvers.joint import solid

from ...assembly import blocks
from ...assembly.records import complex_columns
from .place import projection


def measure():
    grid = blocks.grid("nominal", "fine")
    system = blocks.prepare(grid, blocks.CENTERS["nominal"])
    air = system.without_solid().solve().impedance.item()
    result = system.solve(epsilon_r=blocks.EPS)
    a, b = (
        system.without_solid(1 - i).solve(epsilon_r=e).impedance.item()
        for i, e in enumerate(blocks.EPS)
    )
    heat_a, heat_b = result.absorbed_powers(order=10).tolist()
    return {
        "case": "nominal",
        "refinement": "fine",
        "unknowns": system.unknowns,
        **complex_columns("air_Z", air),
        **complex_columns("A_Z", a),
        **complex_columns("B_Z", b),
        **complex_columns("dZ", result.impedance.item() - air),
        "heat_A_W": heat_a,
        "heat_B_W": heat_b,
        "feed_W": result.accepted_power.item(),
        "radiated_W": result.radiated_power(order=12).item(),
    }


if __name__ == "__main__":
    torch.set_num_threads(1)
    with patch.object(solid, "matrix", projection):
        row = measure()
    with Path(sys.argv[1]).open("x", newline="") as f:
        writer = csv.DictWriter(f, list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print(row)
