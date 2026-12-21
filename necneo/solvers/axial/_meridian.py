"""Axisymmetric Maxwell solve on a graded half meridian in metres."""

from dataclasses import dataclass
from math import isfinite, pi
from numbers import Integral

import numpy as np

from ._types import Section


@dataclass(frozen=True)
class _Rule:
    degree: int
    corner: float  # fraction of the wire radius
    growth: float
    per_wave: int
    pml: int
    reach: float = 1.0


_RULES = (
    _Rule(3, 0.01, 2.7, 10, 9),
    _Rule(3, 0.0015, 2.35, 14, 12),
    _Rule(3, 0.00035, 2.05, 18, 16),
)
_MAX_CELLS = 1024


def _rule(level):
    if isinstance(level, bool) or not isinstance(level, Integral) or not 1 <= level <= len(_RULES):
        raise ValueError("meridian level must be 1, 2 or 3")
    return _RULES[level - 1]


def _edges(stations, radius, k, rule):
    """Grade toward the physical edges and resolve the absorbing layer."""
    wave = 2 * pi / k
    maximum = wave / rule.per_wave
    corner = min(rule.corner * radius, maximum)
    if not 0 < corner <= maximum < np.inf:
        raise ValueError("unresolved meridian scale")

    def grow(start, end):
        edges = [start]
        step = corner
        sign = 1 if start < end else -1
        while abs(end - edges[-1]) > 1.35 * step:
            point = edges[-1] + sign * step
            if point == edges[-1] or len(edges) >= _MAX_CELLS:
                raise ValueError("excessive or unresolved meridian mesh")
            edges.append(point)
            step = min(step * rule.growth, maximum)
        return edges

    # The axis and symmetry plane need no corner grading.
    seq = sorted(set(stations))
    edges = [0.0, *reversed(grow(seq[1], 0.0))]
    for start, end in zip(seq[1:-1], seq[2:], strict=True):
        mid = start + (end - start) / 2
        edges.extend(grow(start, mid)[1:])
        edges.append(mid)
        edges.extend(reversed(grow(end, mid)))
    air = seq[-1] + 0.5 * wave * rule.reach
    edges.extend(grow(seq[-1], air)[1:])
    edges.extend(np.linspace(air, air + 0.6 * wave * rule.reach, rule.pml + 1))
    if len(edges) - 1 > _MAX_CELLS:
        raise ValueError("excessive meridian mesh")
    return np.array(edges), air


def _nodes(edges, degree):
    local = np.arange(degree) / degree
    cells = edges[:-1, None] + np.diff(edges)[:, None] * local
    axis = np.r_[cells.ravel(), edges[-1]]
    if not np.isfinite(axis).all() or not (np.diff(axis) > 0).all():
        raise ValueError("meridian stations too close to resolve")
    return axis


def _grid(section, k, rule):
    if not isfinite(k) or k <= 0:
        raise ValueError("expected a finite positive wavenumber")
    rs = [0.0, section.radius]
    zs = [0.0, section.span / 2, section.length / 2]
    if section.source_radius is not None:
        rs.append(section.source_radius)
    if section.outer:
        rs.extend((section.inner, section.outer))
        zs.extend((section.start, section.end))
    re, air_r = _edges(rs, section.radius, k, rule)
    ze, air_z = _edges(zs, section.radius, k, rule)
    r = _nodes(re, rule.degree)
    cut = np.searchsorted(r, section.radius)
    r = np.insert(r, cut, section.radius)
    z = _nodes(ze, rule.degree)
    return r, z, rule.degree, air_r, air_z


def grid(section: Section, k: float, level: int):
    """Nodal axes, polynomial degree and the starts of the two absorbing layers.

    Duplicate the metal radius in r, inside then outside. Both axes include
    zero. Each element has degree+1 equally spaced nodes including its ends.
    """
    return _grid(section, k, _rule(level))
