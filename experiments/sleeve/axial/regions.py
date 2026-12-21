"""Separate feed and rim contributions using only two fixed-mesh axial fields."""

import csv
from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch

from necneo.solvers._conventions import ETA
from necneo.solvers.axial import _meridian

from .check import ALTERNATE, HERE, REFERENCE
from .study import EPS, solution


def components(field, lo, hi):
    """Square-root weighted derivatives on a clipped axial strip, in Er, Ez order."""
    s, p = field.section, field.degree
    r, z, _, cells = _meridian._connect(s, field.r, field.z, p)
    ir = np.flatnonzero((r[:-1] >= s.inner) & (r[1:] <= s.outer))
    iz = np.flatnonzero((z[:-1] < hi) & (z[1:] > lo))
    q = field.q.numpy().ravel()[cells[np.ix_(ir, iz)]].reshape(len(ir), len(iz), p + 1, p + 1)
    x, w, vr, dr = _meridian._basis(p, p + 3)
    hr, hz = np.diff(r)[ir], np.diff(z)[iz]
    # A physical strip boundary can cut through an element.
    a, b = np.maximum(z[iz], lo), np.minimum(z[iz + 1], hi)
    t = ((a - z[iz])[:, None] + (b - a)[:, None] * x) / hz[:, None]
    nodes = np.arange(p + 1) / p
    shapes = []
    for i, node in enumerate(nodes):
        poly = np.polynomial.Polynomial.fromroots(np.delete(nodes, i))
        shapes.append(poly / poly(node))
    vz = np.stack([shape(t) for shape in shapes], axis=1)
    dz = np.stack([shape.deriv()(t) for shape in shapes], axis=1)
    volume = hr[:, None] * w / (r[ir, None] + hr[:, None] * x)
    weight = np.sqrt(volume[:, None, :, None] * ((b - a)[:, None] * w)[:, None, :])
    er = -vr @ (q - q[:, :, :, :1]) @ dz / hz[:, None, None]
    ez = dr @ (q - q[:, :, :1]) @ vz / hr[:, None, None, None]
    return np.stack([er, ez]) * weight


def regions(name, grid):
    air = solution(name, grid, "transparent")._unit
    coat = solution(name, grid, "lossy")._unit
    s, eps = coat.section, EPS["lossy"]
    length, feed, radius = s.length / 2, s.span / 2, s.radius
    cuts = (0, feed, feed + radius, length - 5 * radius, length - radius, length)
    bands = ("drive", "shoulder", "arm", "last5to1", "last1")
    factor = 2j * pi * coat.k / ETA
    for band, lo, hi in zip(bands, cuts[:-1], cuts[1:], strict=True):
        a, b = (components(field, lo, hi) for field in (air, coat))
        for part, left, right in zip(("radial", "axial"), a, b, strict=True):
            power = (1 / eps).imag / factor.imag * np.vdot(right, right).real
            left = left / air.current.item()
            right = right / coat.current.item()
            shift = 2 * (1 / eps - 1) * (left * right).sum() / factor
            slope = -2 * (right * right).sum() / (factor * eps**2)
            yield dict(
                name=name,
                grid=grid,
                band=band,
                part=part,
                heat_W=power,
                dR=shift.real,
                dX=shift.imag,
                slope_re=slope.real,
                slope_im=slope.imag,
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.out.mkdir(exist_ok=True, parents=True)
    with (args.out / "regions.csv").open("w", newline="") as stream:
        out = None
        for name, grid in [*REFERENCE.items(), *ALTERNATE.items()]:
            for row in regions(name, grid):
                if out is None:
                    out = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator="\n")
                    out.writeheader()
                out.writerow(row)
                stream.flush()
