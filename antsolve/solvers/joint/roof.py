"""Exterior-only PEC model of a whip, finite roof body and coax shield."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np
import torch

from .._conventions import _positive
from . import mesh
from .bond import _axial, _band, _scalar, bonded_rod
from .types import Currents, Port, Surface


@dataclass(frozen=True, eq=False)
class RingCurrents:
    """Transverse cuts with signed one-based RWG labels for forward flux.

    Centres and unit tangents are Cartesian. Positive current follows the
    tangent: away from the body on the whip, toward the case on the shield.
    """

    surface: Surface
    centers: np.ndarray
    tangents: np.ndarray
    labels: np.ndarray

    def index_at_z(self, z) -> int:
        """Return the unique ring whose centre matches z to within 1e-12 m."""
        z = mesh.coordinates(z, name="z")
        if z.ndim:
            raise ValueError("z must be a finite scalar in metres")
        matches = np.flatnonzero(np.isclose(self.centers[:, 2], z, rtol=0, atol=1e-12))
        if not len(matches):
            raise ValueError(f"no ring at z={z.item():g} m")
        if len(matches) > 1:
            raise ValueError(f"ambiguous ring at z={z.item():g} m: multiple matches")
        return int(matches[0])

    def measure(self, body: Currents):
        """Return one peak current phasor in amperes per ring."""
        if body.surface is not self.surface and any(
            not np.array_equal(getattr(body.surface, name, None), getattr(self.surface, name))
            for name in ("points", "triangles", "mapping")
        ):
            raise ValueError("supply currents on the same coax roof mesh")
        if not isinstance(body.j, torch.Tensor) or body.j.shape != (self.surface.n,):
            raise ValueError("expected one current per edge coefficient")
        labels = torch.tensor(self.labels, device=body.j.device, dtype=torch.long)
        return (labels.sign() * body.j[labels.abs() - 1]).sum(dim=1)


@dataclass(frozen=True, eq=False)
class CoaxRoof:
    """Ports and diagnostics for a single connected exterior conductor."""

    surface: Surface
    p1: Port
    p2: Port
    choke: Port | None
    whip: RingCurrents
    shield: RingCurrents
    tem_length: float

    @property
    def ports(self):
        """Ports in order for prepare_surfaces, with the choke last if present."""
        return (self.p1, self.p2) if self.choke is None else (self.p1, self.p2, self.choke)


_BAND = 0.006
_DROP = 0.360
_BEND_START = 0.030
_BEND_END = 0.330
_CASE_LENGTH = 0.045
_FLARE = 0.009


def _route(depth, displacement):
    u = np.clip((depth - _BEND_START) / (_BEND_END - _BEND_START), 0, 1)
    envelope = np.sin(np.pi * u)
    x = displacement * envelope**4
    slope = displacement * (4 * np.pi / (_BEND_END - _BEND_START))
    slope = slope * envelope**3 * np.cos(np.pi * u)
    straight = (u == 0) | (u == 1)
    return np.where(straight, 0, x), np.where(straight, 0, slope)


def _cuts(edges, count, minima):
    total = edges[-1] - edges[0]
    intervals = [max(minima.get(a, 1), round(count * (b - a) / total))
                 for a, b in zip(edges, edges[1:])]
    return np.concatenate([
        *(np.linspace(a, b, n, endpoint=False) for a, b, n in
          zip(edges, edges[1:], intervals)),
        edges[-1:],
    ])


def _whip_cuts(axial, length, height, panels, around):
    if isinstance(axial, Integral):
        mesh.check_size(2 * around * _positive(axial, "axial"))
    start, stop, tol = _band(0, _BAND, length, height)
    cuts = _axial(axial, length, start, stop, tol)
    edge = np.argmin(abs(cuts - stop))
    # Leave unresolved drive boundaries for bonded_rod to reject.
    if edge >= panels or abs(cuts[edge] - stop) > tol or edge == 0:
        return cuts
    mesh.check_size(2 * around * (len(cuts) - 1 + panels - edge))
    count, extra = divmod(panels, edge)
    return np.concatenate([
        *(np.linspace(a, b, count + (i < extra), endpoint=False)
          for i, (a, b) in enumerate(zip(cuts[:edge], cuts[1:edge + 1]))),
        cuts[edge:],
    ])


def _rings(surface, levels, centers, tangents, count, around):
    """Take flux leaving the upstream triangle across each ring edge."""
    vertex = levels[surface.triangles]
    rows, corners = np.nonzero(
        (np.roll(vertex, -1, axis=1) == np.roll(vertex, -2, axis=1))
        & (vertex < np.roll(vertex, -1, axis=1))
    )
    ring = vertex[rows, (corners + 1) % 3]
    use = ring < count
    ring, labels = ring[use], surface.mapping[rows[use], corners[use]]
    if np.any(labels == 0) or not np.all(np.bincount(ring, minlength=count) == around):
        raise ValueError("each transverse ring must have a shared edge per sector")
    labels = labels[np.argsort(ring)].reshape(count, around)
    return RingCurrents(surface, mesh._readonly(centers[:count]),
                        mesh._readonly(tangents[:count]), mesh._readonly(labels))


def _levels(surface, half, indices, height, tube_levels):
    """Identify tube vertices from faces rising above the original plate."""
    levels = np.full(len(surface.points), -1)
    above = half.points[:, 2] > height
    tube = np.unique(half.triangles[above[half.triangles].any(axis=1)])
    levels[indices[tube]] = tube_levels[tube]
    return levels


def coax_roof(
    *, width=0.28, depth=0.20, thickness=0.024, offset=(0.045, 0.0),
    route=1, detour=0.060, around=8, divisions=4, rings=2, vertical=1,
    whip_axial=12, shield_axial=20, case_axial=4, choke=False, port_panels=1,
) -> CoaxRoof:
    """Build a shared RWG mesh and two unit-voltage drives, in metres.

    Route -1 or +1 bows toward the corresponding x direction. Route 0 is
    straight. Endpoints and the case are fixed relative to the mount for
    all routes. The shield drops 360 mm to a 45 mm open sleeve including
    its flare. The whip tip is capped. The two 6 mm drives point from
    body to whip and shield to case. The optional choke drive points
    toward the case, 12 to 18 mm below the underside.

    Axial counts for shield and case are approximate, with cuts at the
    straight sections and bands. A nonzero detour needs at least eight
    bend intervals. Odd bend interval counts miss the exact midpoint;
    shield_axial values 24, 48 and 72 put a node there. Each drive band and
    the case flare have at least port_panels axial cells. Ring currents
    include both body bonds and the shield-to-case joint. The TEM length
    follows the smooth centreline to the source band midpoint, including
    body thickness and the 3 mm from the roof to the whip band midpoint.

    The impressed fields replace feed gaps on continuous metal. The sleeve
    is a zero-thickness case surrogate. The coax interior, dielectric,
    connectors and choke impedance are external to this geometry.
    """
    height = _scalar(thickness, "thickness") / 2
    detour = _scalar(detour, "detour", allow_zero=True)
    route = mesh.coordinates(route, name="route")
    if route.ndim or route not in (-1, 0, 1):
        raise ValueError("route must be -1, 0 or 1")
    if not isinstance(choke, (bool, np.bool_)):
        raise ValueError("choke must be a boolean")
    displacement = route.item() * detour
    radius = 0.003
    # Bound curvature times radius to keep the swept cross sections regular.
    if abs(displacement) * radius * (2 * np.pi / (_BEND_END - _BEND_START))**2 >= 1:
        raise ValueError("detour curvature is too large for the shield radius")

    shield_axial = _positive(shield_axial, "shield_axial")
    case_axial = _positive(case_axial, "case_axial")
    around = _positive(around, "around")
    port_panels = _positive(port_panels, "port_panels")
    mesh.check_size(2 * around * (shield_axial + case_axial))
    mesh.check_size(2 * around * (3 + int(choke)) * port_panels)
    source = _DROP - _BAND
    choke_edges = [0.012, 0.018] if choke else []
    shield = _cuts([0, *choke_edges, _BEND_START, _BEND_END, source, _DROP],
                   shield_axial, dict.fromkeys([source, *choke_edges[:1]], port_panels))
    if displacement and np.count_nonzero((_BEND_START <= shield) & (shield < _BEND_END)) < 8:
        raise ValueError("nonzero detours need at least 8 bend intervals; increase shield_axial")
    case = _cuts([_DROP, _DROP + _FLARE, _DROP + _CASE_LENGTH],
                 case_axial, {_DROP: port_panels})
    cuts = np.r_[shield, case[1:]]

    options = dict(height=height, offset=offset, around=around, divisions=divisions,
                   rings=rings, vertical=vertical)
    whip_length = 0.160
    if port_panels > 1:
        whip_axial = _whip_cuts(whip_axial, whip_length, height, port_panels, around)
    upper = bonded_rod(width, depth, whip_length, 0.002, _BAND,
                       axial=whip_axial, cap=True, **options)
    lower = bonded_rod(width, depth, cuts[-1], radius, _BAND,
                       start=source, axial=cuts, **options)

    top, bottom = upper.surface, lower.surface
    mesh.check_size(len(top.triangles) + len(bottom.triangles))
    points = bottom.points * [1, 1, -1]
    on_tube = bottom.points[:, 2] > height
    ring = np.searchsorted(height + cuts, bottom.points[on_tube, 2])
    offset = np.asarray(offset, dtype=float)
    x, slope = _route(cuts, displacement)
    zeros = np.zeros_like(cuts)
    centers = np.column_stack((offset[0] + x, zeros + offset[1], -height - cuts))
    norm = np.hypot(1, slope)
    tangents = np.column_stack((slope, zeros, -np.ones_like(cuts))) / norm[:, None]
    radial = np.column_stack((1 / norm, zeros, slope / norm))
    flare = np.clip((cuts - _DROP) / _FLARE, 0, 1)
    scale = 1 + (0.015 / radius - 1) * flare
    xy = (points[on_tube, :2] - offset) * scale[ring, None]
    points[on_tube] = centers[ring] + xy[:, :1] * radial[ring] + xy[:, 1:] * [0, 1, 0]

    # The identical wall feet are indexed together with exact coordinates.
    joined, indices = np.unique(np.r_[top.points, points], axis=0, return_inverse=True)
    indices = indices.ravel()
    up, down = np.split(indices, [len(top.points)])
    surface = mesh.surface(joined, np.r_[up[top.triangles], down[bottom.triangles[:, ::-1]]])
    p1 = Port(surface, mesh._readonly(np.pad(upper.drive, ((0, len(bottom.triangles)), (0, 0)))))
    p2 = Port(surface, mesh._readonly(np.pad(
        lower.drive * [1, 1, -1], ((len(top.triangles), 0), (0, 0))
    )))
    choke_port = None
    if choke:
        drive = lower.with_drive(choke_edges[0], choke_edges[1] - choke_edges[0]).drive
        choke_port = Port(surface, mesh._readonly(np.pad(
            drive * [1, 1, -1], ((len(top.triangles), 0), (0, 0))
        )))

    upper_z = np.unique(top.points[top.points[:, 2] >= height, 2])
    upper_levels = np.searchsorted(upper_z, top.points[:, 2])
    whip_centers = np.column_stack((np.tile(offset, (len(upper_z), 1)), upper_z))
    whip_tangents = np.tile([0., 0., 1.], (len(upper_z), 1))
    whip = _rings(surface, _levels(surface, top, up, height, upper_levels),
                  whip_centers, whip_tangents, len(upper_z) - 1, around)

    lower_levels = np.zeros(len(bottom.points), dtype=int)
    lower_levels[on_tube] = ring
    shield_current = _rings(surface, _levels(surface, bottom, down, height, lower_levels),
                            centers, tangents, len(shield), around)

    # Integrate eight panels on the first half and double by symmetry.
    nodes, weights = np.polynomial.legendre.leggauss(16)
    step = (_BEND_END - _BEND_START) / 16
    depths = _BEND_START + step * (np.arange(8)[:, None] + (nodes + 1) / 2)
    _, slope = _route(depths, displacement)
    excess = step * ((slope**2 / (np.hypot(1, slope) + 1)) @ weights).sum()
    tem_length = 2 * height + _DROP + excess
    return CoaxRoof(surface, p1, p2, choke_port, whip, shield_current, float(tem_length))
