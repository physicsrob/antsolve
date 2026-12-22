"""A resolved conducting tube and a rectangular plate with a common rim."""

from dataclasses import dataclass, replace
from itertools import product
from numbers import Integral

import numpy as np
import torch

from .._conventions import _positive
from . import mesh
from .types import Currents, Port, Surface


def _scalar(x, name, *, allow_zero=False):
    x = mesh.coordinates(x, name=name)
    if x.ndim or (x < 0 if allow_zero else x <= 0):
        requirement = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{name} must be a {requirement} scalar in metres")
    return x.item()


def _band(start, span, length, height):
    start = _scalar(start, "start", allow_zero=True)
    span = _scalar(span, "span")
    tolerance = 32 * np.finfo(float).eps * max(length, height)
    if span <= tolerance or start + span > length + tolerance:
        raise ValueError("drive must be a resolvable band within the rod")
    return start, min(start + span, length), tolerance


def _axial(axial, length, start, stop, tol):
    """Grade both ends, preserving the exact edges of the impressed field."""
    if isinstance(axial, Integral):
        n = _positive(axial, "axial")
        t = np.linspace(0, length, n + 1)
        count = n // 8
        if count:
            head = t[count] * np.linspace(0, 1, count + 1) ** 1.5
            t[: count + 1] = head
            t[-count - 1 :] = length - head[::-1]
        for edge in (start, stop):
            if abs(t - edge).min() > tol:
                t = np.sort(np.append(t, edge))
    else:
        t = mesh.coordinates(axial, name="axial")
        if t.ndim != 1 or len(t) < 2 or t[0] != 0 or abs(t[-1] - length) > tol:
            raise ValueError("axial cuts must run from zero to length")
        t = t.copy()
        t[-1] = length
    if (np.diff(t) <= tol).any():
        raise ValueError("axial cuts must be increasing and resolvable")
    return t


def _field(surface, height, start, stop, tol):
    z = surface.xyz[:, :, 2] - height
    cut = np.unique(z[z >= 0])
    lo, hi = (cut[np.argmin(abs(cut - edge))] for edge in (start, stop))
    if abs(lo - start) > tol or abs(hi - stop) > tol or lo >= hi:
        raise ValueError("both drive edges must coincide with axial cuts")
    on = (z.min(axis=1) >= lo) & (z.max(axis=1) <= hi) & (z.max(axis=1) > z.min(axis=1))
    drive = np.zeros((len(z), 3))
    drive[on, 2] = 1 / (hi - lo)
    drive.setflags(write=False)
    return drive


@dataclass(frozen=True, eq=False)
class BondedRod(Port):
    """One voltage span on the rod. The plate and tube share one mesh."""

    height: float
    grounded: bool = False

    def with_drive(self, start, span):
        """Another port on this metal, between existing axial cuts in metres."""
        length = self.surface.points[:, 2].max() - self.height
        interval = _band(start, span, length, self.height)
        return replace(self, drive=_field(self.surface, self.height, *interval))

    def rim_current(self, body: Currents):
        """Peak amperes entering the rod from the roof, positive upward."""
        s = body.surface
        if (
            not isinstance(s, Surface)
            or not np.array_equal(s.points, self.surface.points)
            or not np.array_equal(s.triangles, self.surface.triangles)
            or not np.array_equal(s.mapping, self.surface.mapping)
        ):
            raise ValueError("supply currents on the same bonded rod")
        if not isinstance(body.j, torch.Tensor) or body.j.shape != (s.n,):
            raise ValueError("expected one current per edge coefficient")
        z = s.xyz[:, :, 2]
        # The local flux leaving the tube at its lower edge points down.
        lower = (z == self.height).sum(axis=1) == 2
        rows = lower & (z.max(axis=1) > self.height)
        labels = s.mapping[rows][z[rows] > self.height].astype(np.int64)
        return -(
            torch.from_numpy(np.sign(labels)) * body.j[torch.from_numpy(abs(labels) - 1)]
        ).sum()


def _halves(size, offset, divisions):
    """Split the edge count in proportion to each distance from the rod."""
    minus, plus = size / 2 + offset, size / 2 - offset
    if min(minus, plus) <= 0:
        raise ValueError("offset must place the rod inside the plate")
    count = min(max(round(divisions * (minus / size)), 1), divisions - 1)

    def grade(distance, n):
        return distance * (1 - np.linspace(1, 0, n + 1) ** 1.5)

    return ((-1, grade(minus, count)), (1, grade(plus, divisions - count)))


def _split(grid, *, omit_center=False):
    """Split each cell on the diagonal from its inner to its outer corner."""
    quad = np.stack((grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:]), axis=2)
    cells = quad.reshape(-1, 4, 3)
    if omit_center:
        cells = cells[1:]
    return cells[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3, 3)


def _sector(radius, around, rings, outer, height, t, cap):
    """One eighth of the tube and concentric roof rings in local coordinates."""
    angle = np.linspace(0, np.pi / 4, around // 8 + 1)
    radial = np.stack((np.cos(angle), np.sin(angle), np.zeros_like(angle)), axis=1)
    # Exact mirror coincidence, even when cos(pi/4) and sin(pi/4) differ.
    radial[-1, 1] = radial[-1, 0]
    arc = np.geomspace(radius, outer, rings + 1)[:, None, None] * radial
    arc[:, :, 2] = height
    tube = arc[0, :, None, :] + t[None, :, None] * [0, 0, 1]
    parts = [_split(tube), _split(arc)]
    if cap:
        tip = (0, 0, height + t[-1])
        ring = tube[:, -1]
        parts.append(np.array([[tip, a, b] for a, b in zip(ring, ring[1:])]))
    return np.concatenate(parts), arc[-1]


def _bridge(arc, u, v, height):
    """Join the outer arc to the first rectangular grid cell without a cap."""
    p, q = (u, 0, height), (u, v, height)
    mid = (len(arc) - 1) // 2
    return np.array(
        [
            [arc[mid], p, q],
            *([a, p if i < mid else q, b] for i, (a, b) in enumerate(zip(arc, arc[1:]))),
        ]
    )


def _horizontal(u, v, height=0, *, omit_center=False):
    grid = np.empty((len(u), len(v), 3))
    grid[:, :, 0], grid[:, :, 1], grid[:, :, 2] = u[:, None], v, height
    return _split(grid, omit_center=omit_center)


def _margins(screen, cells, width, depth):
    """Continue the square wall footprint to a finite counterpoise."""
    size = mesh.coordinates(screen, name="screen")
    if size.shape not in ((), (2,)) or (size <= [width, depth]).any():
        raise ValueError("screen must extend beyond all four walls")
    # Half steps at both the convex rim and the base of the box.
    t = np.linspace(0, 1, cells + 1)
    if cells > 1:
        t[1:-1] = (np.arange(1, cells) - 0.5) / (cells - 1)
    return ((size - [width, depth]) / 2)[:, None] * t


def _mesh(x, y, sector, arc, height, vertical, offset, grounded, margins):
    faces = []
    if height:
        wall_z = height * (1 - np.linspace(1, 0, vertical + 1) ** 1.5)
    for (sx, u), (sy, v) in product(x, y):
        # The inner cell of each quadrant is replaced by the graded rings.
        pieces = [_horizontal(u, v, height, omit_center=True)]
        if margins is not None:
            # The four wall feet and the edges of the aperture share
            # coordinates. There is no hidden sheet under the box.
            a, b = u[-1] + margins[0], v[-1] + margins[1]
            pieces.extend((_horizontal(u, b), _horizontal(a, np.r_[v, b[1:]])))
        for swap, a, b in ((False, u, v), (True, v, u)):
            parts = [sector, _bridge(arc, a[1], b[1], height)]
            if height:
                wall = np.empty((len(b), len(wall_z), 3))
                wall[:, :, 0], wall[:, :, 1], wall[:, :, 2] = a[-1], b[:, None], wall_z
                parts.append(_split(wall))
            wedge = np.concatenate(parts)
            pieces.append(wedge[:, ::-1, [1, 0, 2]] if swap else wedge)
        group = np.concatenate(pieces)
        if sx != sy:
            group = group[:, ::-1]
        faces.append(group * [sx, sy, 1] + [*offset, 0])
    xyz = np.concatenate(faces)
    if grounded:
        # Mirroring reverses winding. The wall feet of both halves use
        # identical edges so the axial current can cross the ground plane.
        xyz = np.concatenate((xyz, xyz[:, ::-1] * [1, 1, -1]))
    # Coincident vertices are exact by construction. Do not round a small
    # clearance or a short voltage span into a spurious connection.
    points, indices = np.unique(xyz.reshape(-1, 3), axis=0, return_inverse=True)
    return mesh.surface(points, indices.reshape(-1, 3))


def bonded_rod(
    width,
    depth,
    length,
    radius,
    span,
    *,
    height=0.0,
    offset=(0.0, 0.0),
    start=0.0,
    around=8,
    axial=16,
    rings=6,
    divisions=4,
    vertical=4,
    cap=False,
    grounded=False,
    screen=None,
    screen_cells=8,
) -> BondedRod:
    """A vertical PEC tube joined around a hole in a horizontal plate.

    Dimensions are fixed in metres. The rectangular plate is centered at
    (0, 0, height). Positive height adds four side walls down to z=0.
    The bottom remains open. The rod axis goes up from (*offset, height)
    and its polygon vertices lie at radius. The tip is open unless
    cap=True. The unit voltage acts over span of continuous metal
    beginning start metres above the plate.

    Set grounded=True to join the bottom of the four walls to an
    infinite PEC plane. This option requires an open tip. The mesh
    includes the image below z=0. Use these ports alone with the default solver,
    without a separate ground argument. Their current and power are
    measured on the physical side.

    Alternatively give screen as a side length or (width, depth) in
    metres for a centered finite PEC sheet at z=0. Each margin outside
    the box has screen_cells intervals. The walls join the sheet around
    a rectangular aperture with the same footprint as the box.

    Use a multiple of eight for around and an even number of divisions
    along each plate edge. Refine the roof rings, rod intervals and
    vertical wall divisions separately. An integer axial count grades
    the ends and adds drive cuts as necessary. Alternatively give all
    increasing axial cuts from 0 to length, including both drive edges.
    """
    width, depth = _scalar(width, "width"), _scalar(depth, "depth")
    length, radius = _scalar(length, "length"), _scalar(radius, "radius")
    height = _scalar(height, "height", allow_zero=True)
    if not np.isfinite(height + length):
        raise ValueError("rod tip must be finite")
    offset = mesh.coordinates(offset, name="offset")
    if offset.shape != (2,):
        raise ValueError("offset must be an x,y pair in metres")
    around, rings = _positive(around, "around"), _positive(rings, "rings")
    divisions, vertical = _positive(divisions, "divisions"), _positive(vertical, "vertical")
    if around % 8 or divisions % 2:
        raise ValueError("around must be a multiple of eight and divisions must be even")
    count = _positive(axial, "axial") if isinstance(axial, Integral) else 1
    if not all(isinstance(v, (bool, np.bool_)) for v in (cap, grounded)):
        raise ValueError("cap and grounded must be booleans")
    if grounded and (not height or cap):
        raise ValueError("a grounded box needs positive wall height and an open rod tip")
    screen_cells = _positive(screen_cells, "screen_cells")
    if screen is not None and (not height or grounded):
        raise ValueError("a finite screen needs positive wall height and grounded=False")
    copies = 2 if grounded else 1
    edge = divisions + (2 * screen_cells if screen is not None else 0)
    faces = 2 * edge**2 + (8 * divisions * vertical if height else 0)
    faces += around * (2 * rings + 1 + int(cap))
    mesh.check_size(copies * (faces + 2 * count * around))
    interval = _band(start, span, length, height)
    t = _axial(axial, length, *interval)
    mesh.check_size(copies * (faces + 2 * (len(t) - 1) * around))
    x, y = _halves(width, offset[0], divisions), _halves(depth, offset[1], divisions)
    outer = 0.7 * min(d[1] for _, d in x + y)
    if radius >= outer:
        raise ValueError(
            "rod and roof rings must fit inside the first grid cells. "
            "Use fewer divisions or more clearance"
        )
    sector, arc = _sector(radius, around, rings, outer, height, t, cap)
    margins = None if screen is None else _margins(screen, screen_cells, width, depth)
    surface = _mesh(x, y, sector, arc, height, vertical, offset, grounded, margins)
    return BondedRod(surface, _field(surface, height, *interval), height, bool(grounded))
