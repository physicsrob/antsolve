"""Measure apparent extra end capacitance on a constant-potential cylinder."""

from argparse import ArgumentParser
import csv
from math import pi
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from .yee import A, B, C, H, axial_mesh, radial_mesh

EPS = 1e3 / (C * 376.73)  # pF/mm


def cylinder(end, radial, cells, region="all", offset=0):
    """Half cylinder mirrored at z=0. End wall and outer cylinder grounded."""
    r = radial_mesh(A, B, radial, end).real
    z = axial_mesh(cells, end, region).real
    r, z = r[r <= end], z[z <= end]
    metal = (z[:, None] <= H) & (r[None, :] <= A)
    # Move the end through a fixed outer domain, preserving the cell count.
    z = z + offset * np.where(z <= H, z / H, (end - z) / (end - H))
    free = (~metal) & (z[:, None] < end) & (r[None, :] < end)
    iz = np.arange(metal.size).reshape(metal.shape)
    radial_mid = (r[:-1] + r[1:]) / 2
    axial_mid = (z[:-1] + z[1:]) / 2
    axial_volume = np.diff(np.r_[0, axial_mid, end])
    radial_volume = np.diff(np.r_[0, radial_mid, end] ** 2) / 2
    kr = axial_volume[:, None] * (radial_mid / np.diff(r))[None, :]
    kz = radial_volume[None, :] / np.diff(z)[:, None]
    i = np.r_[iz[:, :-1].ravel(), iz[:-1, :].ravel()]
    j = np.r_[iz[:, 1:].ravel(), iz[1:, :].ravel()]
    weight = 2 * pi * EPS * np.r_[kr.ravel(), kz.ravel()]
    mat = coo_matrix(
        (np.r_[weight, -weight, weight, -weight], (np.r_[i, i, j, j], np.r_[i, j, j, i])),
        shape=(metal.size, metal.size),
    ).tocsc()
    v = metal.ravel().astype(float)
    keep = free.ravel()
    rhs = -(mat @ v)[keep]
    v[keep] = spsolve(mat[keep, :][:, keep], rhs, permc_spec="MMD_AT_PLUS_A")
    charge = (mat @ v).reshape(metal.shape)
    c = charge[metal].sum()
    energy = np.dot(weight, (v[i] - v[j]) ** 2)
    return dict(
        end_mm=end,
        radial=radial,
        cells=cells,
        region=region,
        offset_mm=offset,
        n=keep.sum(),
        charge_pC=c,
        twice_energy_pJ=energy,
    )


def generate():
    for outer, factor in ((3, 1), (6, 1), (3, 2)):
        for count, zone, delta in (
            (10, "all", 0),
            (160, "tip", 0),
            (160, "all", 0),
            (160, "all", -0.25),
            (160, "all", 0.25),
        ):
            yield cylinder(outer * H, factor, count, zone, delta)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with args.out.open("x", newline="") as f:
        writer = None
        for row in generate():
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(
                row["end_mm"],
                row["radial"],
                row["cells"],
                row["region"],
                row["offset_mm"],
                row["charge_pC"],
                flush=True,
            )
