"""Mann table 2.3 on a square PEC sheet in air, with a matched disk control."""

from dataclasses import dataclass, replace
from math import ceil

import numpy as np

from antsolve.solvers.joint import mesh
from antsolve.solvers.joint.bond import bonded_rod
from antsolve.solvers.joint.types import K_PER_HZ

from .observe import solve
from .sector import eighth

SIDE = 1.22
RADIUS = 0.003175


@dataclass(frozen=True)
class Grid:
    side: int
    around: int
    rings: int
    axial: int
    foot: int


def grid(length, mhz, level):
    """Grade the return path, the rod and its ends, including both feed controls."""
    widths = SIDE * mhz / 299.8
    side = 2 * max((6, 9, 12)[level], ceil((5, 8, 10)[level] * widths))
    axial = max((12, 20, 30)[level], ceil(length / (0.012, 0.008, 0.006)[level]))
    return Grid(side, (8, 16, 24)[level], (10, 16, 24)[level], axial, (4, 8, 12)[level])


def _disk(port):
    """Map the outer Cartesian grid to a polygon of exactly the square's area."""
    s = port.surface
    p = s.points.copy()
    x = np.abs(p[:, :2]).max(axis=1)
    rim = x == SIDE / 2
    angles = np.sort(np.arctan2(p[rim, 1], p[rim, 0]))
    unit_area = np.sin(np.roll(angles, -1) - angles).sum() / 2
    radius = SIDE / np.sqrt(unit_area)
    # Keep the rod and the concentric grading around its foot unchanged.
    first = np.min(np.abs(p[rim & (p[:, 1] != 0), 1]))
    keep = (x >= first) & (p[:, 2] == 0)
    r = np.linalg.norm(p[keep, :2], axis=1)
    p[keep, :2] *= (radius * x[keep] / (SIDE / 2) / r)[:, None]
    return replace(port, surface=mesh.surface(p, s.triangles))


def geometry(length, cfg, *, disk=False, cap=False):
    # The report drives one center segment of the full image. Keep its exact
    # physical half-width on the monopole. Include half/double-width trials.
    count = 2 * round(length / 0.009525 - 0.5) + 1
    span = length / count
    head = np.linspace(0, 2 * span, cfg.foot + 1)
    middle = np.linspace(2 * span, length - 2 * span, cfg.axial + 1)
    tip = length - head[::-1] ** 1.5 / np.sqrt(2 * span)
    t = np.r_[head, middle[1:-1], tip]
    source = bonded_rod(
        SIDE,
        SIDE,
        length,
        RADIUS,
        span,
        axial=t,
        divisions=cfg.side,
        around=cfg.around,
        rings=cfg.rings,
        cap=cap,
    )
    return (_disk(source) if disk else source), span


def predict(height_mm, mhz, cfg, *, disk=False, cap=False, **quadrature):
    port, span = geometry(height_mm / 1000, cfg, disk=disk, cap=cap)
    base = eighth(port)
    trials = [base, *(base.with_drive(0.0, span * f) for f in (0.5, 2.0))]
    answer = solve(trials, mhz * 1e6 * K_PER_HZ, **quadrature)
    return dict(unknowns=base.surface.n, span_mm=1000 * span, **answer)
