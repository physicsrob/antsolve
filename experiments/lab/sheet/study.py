"""Regenerate the independent IE sweep and integrated tip charges."""

import argparse
import csv
from math import pi
from pathlib import Path

import numpy as np

from ...assembly.feed.geometry import quadratic
from .solve import A, GRIDS, LENGTH, TIP, solve

HERE = Path(__file__).parent
CENTRE = 0.422578
GRID = (CENTRE, 0.40, 0.43716, 0.46566, 0.48539)


def current(sheet, coeff, depth_mm):
    """Net +z current on the upper metal at distance depth_mm below the rim."""
    g = sheet.contour
    r, z = g.start.T / sheet.scale
    depth = TIP - z
    active = (np.abs(r - A) < 1e-8) & (g.tangent[:, 1] < 0) & (z > 0)
    panel = np.flatnonzero(active & (depth <= depth_mm))[-1]
    u = (depth_mm - depth[panel]) * sheet.scale / g.length[panel]
    if not -1e-10 <= u <= 1 + 1e-10:
        raise ValueError("Sample outside upper metal panel")
    shape = quadratic(np.array([u]))[0]
    return shape @ ((g.J[3 * panel : 3 * panel + 3] @ coeff) / g.length[panel])


def profile(sheet, coeff, x):
    """Charge on each terminal strip from current continuity at its inner cut."""
    if abs(current(sheet, coeff, 0)) > 1e-13:
        raise ValueError("Nonzero net rim current")
    centre = current(sheet, coeff, TIP)
    omega = 2 * pi * 299.8e9 * x / LENGTH
    for d in (0.1, 1, 4, 8, TIP):
        ampere = current(sheet, coeff, d)
        q = ampere * 1e12 / (1j * omega)
        relative = ampere / centre
        yield dict(
            depth_mm=d,
            real_pC=q.real,
            imag_pC=q.imag,
            relative_real=relative.real,
            relative_imag=relative.imag,
            magnitude_fraction=abs(relative),
        )


def write(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def generate(grid):
    rows = []
    charges = []
    points = GRID if grid in ("coarse", "fine") else (CENTRE,)
    if grid == "close":
        points = (CENTRE, 0.422576)  # bracket the B zero on an additional refinement
    if grid == "markers":
        points = (0.39385, 0.40161, 0.42923)  # additional exact Jiao marker abscissas
    resolution = GRIDS["fine" if grid == "markers" else grid]
    for x in points:
        result, sheet, ca, cd, plain = solve(resolution, x)
        rows.append(result)
        print(grid, x, f"{result['G_mS']:.6f} {result['B_mS']:+.6f}j mS", flush=True)
        if x == CENTRE:
            for name, coeff in [("coated", cd - ca), ("bare", plain)]:
                charges.extend(dict(case=name, **p) for p in profile(sheet, coeff, x))
    write(HERE / (grid + ".csv"), rows)
    if charges:
        write(HERE / (grid + "_charge.csv"), charges)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("grids", nargs="+", choices=(*GRIDS, "markers"))
    for level in cli.parse_args().grids:
        generate(level)
