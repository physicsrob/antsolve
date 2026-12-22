"""Axisymmetric coax-fed PEC monopole on a flange or circular disk."""

from dataclasses import dataclass, replace
from math import isfinite, pi

import numpy as np
import torch

from .._conventions import ETA, K_PER_HZ, _coordinates, _positive, _shape, voltage as _voltage
from . import CoaxialFeed, _coax, _fronts, _meridian
from ._solve import _Solution, _fixed, _jacket
from ._types import Field, Section


@dataclass(frozen=True, eq=False)
class MonopoleSolution(_Solution):
    """Physical monopole quantities at the specified TEM reference plane."""

    line_impedance: float
    reflection: torch.Tensor


def _geometry(height, radius, feed, jacket, screen_radius):
    height = _fixed(height, "height")
    radius = _fixed(radius, "radius")
    if not isinstance(feed, CoaxialFeed):
        raise ValueError("feed must be a CoaxialFeed")
    name = "reference_distance"
    if _shape(feed.reference_distance, name) != ():
        raise ValueError("reference_distance must be a fixed scalar in metres")
    feed = CoaxialFeed(
        _fixed(feed.pin_radius, "pin_radius"),
        _fixed(feed.wall_radius, "wall_radius"),
        _fixed(feed.epsilon_r, "coax epsilon_r"),
        _fixed(feed.pin_height, "pin_height", zero=True),
        _coordinates(feed.reference_distance, name=name, limit=1).item(),
    )
    if feed.pin_radius >= feed.wall_radius:
        raise ValueError("the coax requires pin_radius < wall_radius")
    if feed.pin_height >= height:
        raise ValueError("pin_height must be below the rod tip")
    if feed.pin_height == 0 and radius > feed.pin_radius:
        raise ValueError("a rod wider than the pin needs positive pin_height above the aperture")
    if screen_radius is not None:
        screen_radius = _fixed(screen_radius, "screen_radius")
        if screen_radius <= feed.wall_radius:
            raise ValueError("screen_radius must extend beyond the coax wall")
    section, epsilon = _jacket(Section(2 * height, radius, 0), jacket, feed.pin_height)
    if section.outer and section.start < feed.pin_height and section.inner < feed.pin_radius:
        raise ValueError("the jacket intersects the projecting pin")
    return section, epsilon, feed, screen_radius


def _grid(section, feed, screen, k, rule):
    radius = min(section.radius, feed.pin_radius, feed.wall_radius - feed.pin_radius)
    rs = [0, section.radius, feed.pin_radius, feed.wall_radius, section.inner, section.outer]
    if screen:
        rs.append(screen)
    zs = [0, feed.pin_height, section.start, section.end, section.length / 2]
    # Unlike a symmetry plane, the flange has physical edges. Resolve
    # them from z=0 on both sides, including a short exposed pin.
    first = min(rule.corner * radius, min(z for z in zs if z > 0) / 2, pi / k / rule.per_wave)
    re, air_r = _meridian._edges(rs, radius, k, rule)
    ze, air_z = _meridian._edges([*zs, first], radius, k, rule)
    air_below = 0.0
    if screen:
        below, air_below = _meridian._edges([0, first], radius, k, rule)
        ze = np.r_[-below[:0:-1], ze]
    r = _meridian._nodes(re, rule.degree)
    z = _meridian._nodes(ze, rule.degree)
    if screen:
        z = np.insert(z, np.searchsorted(z, 0), 0.0)
    return re, ze, r, z, air_r, air_z, air_below


def _connect(section, feed, screen, re, ze, r, z, p):
    labels = np.arange(len(r) * len(z)).reshape(len(r), len(z))
    labels[0] = 0  # regularity on axis
    mouth = int(np.searchsorted(z, 0, side="right")) - 1
    iz = p * np.arange(len(ze) - 1)
    if screen:
        # Distinct traces on PEC, shared trace (hence flux continuity)
        # at and beyond the rim. The aperture opens only on the top.
        labels[r >= screen, mouth] = labels[r >= screen, mouth - 1]
        iz += ze[:-1] >= 0
    node = np.arange(p + 1)
    rows = p * np.arange(len(re) - 1)[:, None] + node
    cols = iz[:, None] + node
    cells = labels[rows[:, None, :, None], cols[None, :, None, :]]
    metal = np.where(ze[:-1] < feed.pin_height, feed.pin_radius, section.radius)
    active = (ze[:-1] >= 0) & (ze[1:] <= section.length / 2)
    cells[active & (re[1:, None] <= metal)] = 0
    slot = labels[(r >= feed.pin_radius) & (r <= feed.wall_radius), mouth]
    return labels, cells.reshape(len(rows), len(cols), -1), slot


def solve(
    *,
    height,
    radius,
    frequency_hz,
    feed,
    screen_radius,
    jacket,
    voltage,
    level,
    limit_bytes,
    max_matrix_bytes,
):
    section, epsilon, feed, screen = _geometry(height, radius, feed, jacket, screen_radius)
    k = _fixed(frequency_hz, "frequency_hz") * K_PER_HZ
    if not k or not isfinite(2 * pi / k):
        raise ValueError("unresolved monopole wavelength")
    v = _voltage(voltage, 1)
    if v == 0:
        raise ValueError("a driven monopole requires nonzero voltage")
    rule = _meridian._rule(level)
    p = rule.degree
    limit = _positive(limit_bytes, "limit_bytes")
    re, ze, r, z, air_r, air_z, below = _grid(section, feed, screen, k, rule)
    left, right = np.searchsorted(re, [feed.pin_radius, feed.wall_radius])
    base = _fronts.preflight(
        (len(r), len(z)), p, limit, max_matrix_bytes, port_size=int(right - left) * p + 1
    )
    labels, cells, slot = _connect(section, feed, screen, re, ze, r, z, p)
    elements = _meridian._Elements(section, k, re, ze, p, air_r, air_z, epsilon, air_below=below)
    port = _coax.match(elements.kr[left:right], elements.mr[left:right], k, feed)
    boundary = slot, port.operator
    rhs = port.drive.new_zeros(labels.size)
    idx = torch.from_numpy(slot)
    rhs[idx] = port.drive
    u = _fronts.solve(cells, rhs, elements, base, limit, max_matrix_bytes, boundary=boundary)
    with torch.no_grad():
        residual = elements.residual(cells, u.detach(), rhs, boundary=boundary)
    if not residual <= 1e-4:
        raise ArithmeticError(
            f"unresolved monopole equations (relative residual {residual:.3g}). "
            "Check for nearly coincident pin, jacket or screen boundaries."
        )
    reflection, current, scale = port.terminal(u[idx], feed.reference_distance)
    unit = scale * u
    energy = _meridian._energy(elements.coat, p, re, ze, cells, unit)
    heat = (1 / epsilon).imag * energy * (ETA / (4 * pi * k))
    _meridian._check_power(current, heat)
    if not torch.isfinite(current * v) or not torch.isfinite(heat * v.abs().square()):
        raise ArithmeticError("nonfinite solution, rescale the excitation")
    # The radiation contour must enclose the entire aperture and disk.
    contour = replace(section, outer=max(section.outer, screen or feed.wall_radius))
    field = Field(
        contour,
        k,
        p,
        r,
        z,
        air_r,
        air_z,
        unit[torch.from_numpy(labels)],
        current,
        heat,
        residual,
        below,
    )
    return MonopoleSolution(v, field, port.impedance, reflection)
