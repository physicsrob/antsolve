"""Reaction between annular end charges and a cylindrical side sheet.

Average the cap azimuth first so that a common rim leaves only an
integrable logarithm in the radial and axial coordinates.
"""

from collections import namedtuple
from math import acosh, asinh, ceil, cos, hypot, pi, sin, sqrt

import numpy as np
from numba import njit

from . import caps, geometry, kernel
from .geometry import (
    Frame,
    Panel,
    add,
    at,
    cross,
    dot,
    mul,
    norm,
    norm2,
    read,
    shifted,
    sub,
    unpack,
)
from .rings import MAX_RING_NODES, WIDTH, grids, ring_count, ring_grid, ring_nodes

# Source cylindrical coordinates about the cap axis and rho-s, then the
# cap meridian direction and the source radial direction.
Point = namedtuple("Point", "z rho offset radial normal")
# One cap rim against one side panel, whose moments go to out[:, row:, col:].
# The last three members are work buffers reused by every quadrature point.
CapSide = namedtuple(
    "CapSide",
    "rim a b s k m order rule local derivative out row col moments field profile",
)


@njit
def _average(cache, d2, r, rho, k, order):
    """Ring average (value, distance, scale) as in caps.ring, at any phase."""
    p = r * rho
    if k * sqrt(d2 + 4 * p) <= 1:
        return caps.ring(d2, p, k)
    # At large electrical distance from this thin annulus the
    # periodic integrand is smooth. Include both sides of each chord.
    count = 1
    if p > 0:
        count = ring_count(2 * asinh(sqrt(d2 / (4 * p))), r, 0, k, order)
    grid = ring_grid(cache, count)
    n = grid.shape[0]
    total = 0.0
    distance = 0.0
    scale = 0.0
    for i in range(n // 2 + 1):
        chord = 2 * p * (1 - grid[i, 1])
        length = sqrt(d2 + chord)
        phase = k * length
        weight = (1.0 if i == 0 or 2 * i == n else 2.0) / (4 * pi * n * length)
        value = weight * cos(phase)
        slope = -(value + weight * phase * sin(phase)) / (d2 + chord)
        total += value
        distance += d2 * slope
        scale += chord * slope
    return total, distance, scale


@njit
def _gap(side, x, t):
    """Radial distance from the side point to the cap radius at t."""
    span = side.b - side.a
    if not side.local:
        return side.a + span * t - x.rho
    # For a detached sleeve the fixed metal lies at s<a.
    # Keep the gap and the small change in rho separate.
    if side.s == side.b:
        return span * (t - 1.0) - x.offset
    return (side.a - side.s) + span * t - x.offset


@njit
def _radial(side, cache, x):
    """Fill side.moments with the cap moments of the field of one side point.

    Subdivide towards both sets of profile poles and the nearest
    point of the side sheet. The radial coordinate is dimensionless.
    """
    rim = side.rim
    rule = side.rule
    moments = side.moments
    field = side.field
    profile = side.profile
    span = side.b - side.a
    outer = side.s == side.b
    moments[:] = 0.0
    # Visit the intervals from left to right. The current one is number
    # index of the 2^depth equal parts of [0, 1] at its level.
    h = 1.0
    depth = 0
    index = 0
    while True:
        lo = index * h
        mid = lo + 0.5 * h
        if (
            h > 0.85 * min(mid + 1 / 64, 1 - mid + 1 / 20)
            or h * span > hypot(x.z, _gap(side, x, mid))
            or side.k * h * span > 3
        ):
            if depth == 56:
                raise ValueError("unresolved annular radius")
            h *= 0.5
            depth += 1
            index *= 2
            continue
        for i in range(rule.shape[1]):
            t = lo + h * rule[0, i]
            r = side.a + span * t
            dr = _gap(side, x, t)
            d2 = dr * dr + x.z * x.z
            value, distance, scale = _average(cache, d2, r, x.rho, side.k, side.order)
            field[0] = value
            if side.derivative:
                slope = distance / d2
                turn = scale / (2 * x.rho) if x.rho > 0 else 0.0
                if side.local:
                    # Differentiate d^2=(r-rho)^2+z^2 before dividing
                    # by it. At the outer rim both points move together.
                    dz = dot(x.normal, rim.t) if outer else 0.0
                    du = dot(x.normal, x.radial) if outer else 0.0
                    field[0] = slope * (dr * (t - du) + x.z * dz) + scale * t / (2 * r) + turn * du
                else:
                    grad = add(mul(rim.t, slope * x.z), mul(x.radial, turn - slope * dr))
                    field[0] = -grad[0]
                    field[1] = -grad[1]
                    field[2] = -grad[2]
                    field[3] = t * (slope * dr + scale / (2 * r))
                    field[4] = dot(grad, x.normal)
            caps.shapes(t, profile)
            for c in range(moments.shape[0]):
                v = h * rule[1, i] * field[c]
                for j in range(7):
                    moments[c, j] += profile[j] * v
        while index & 1:  # a finished second half completes its parent
            index >>= 1
            depth -= 1
            h *= 2
        if depth == 0:
            return
        index += 1


@njit
def _project(side, cache, x, f, terms, linear, weight):
    """Add one side point to the panel moments, with azimuthal factors f[:terms]."""
    _radial(side, cache, x)
    out = side.out
    col = side.col
    last = col + 2 * side.m + 1
    for c in range(side.moments.shape[0]):
        for j in range(7):
            row = side.row + j
            v = side.a * weight * side.moments[c, j]
            out[c, row, col] += v
            for i in range(1, terms):
                out[c, row, col + i] += f[i] * v
            out[c, row, last] += linear * v


@njit
def _sample(side, cache, y, path, linear, weight, straight, bend):
    """Integrate around the side cross section y at distance path along the tube."""
    rim = side.rim
    s = side.s
    m = side.m
    if straight:
        # Coaxial annulus. The side azimuth integrates out exactly,
        # leaving just the constant and linear means.
        f = ring_grid(cache, 1)[0]
        _project(side, cache, Point(path, s, 0.0, rim.e, rim.e), f, 1, linear, weight)
        return
    if side.local and path <= 3.2 * side.b:
        # Only the transported normal changes with the side azimuth.
        # Near a bend account for the narrow inner longitudinal scale.
        n = 24 + 2 * m + 2 * max(0, side.order - 8)
        if bend > 0:
            need = 2 * m + 2 + (18 + side.order) / acosh(1 / (s * bend))
            if not need <= MAX_RING_NODES:
                raise ValueError("tight cap bend")
            n = max(n, int(ceil(need)))
    else:
        n = ring_nodes(y, rim, s, side.b, m, side.k, side.order)
    grid = ring_grid(cache, n)
    n = grid.shape[0]
    center = sub(y.p, mul(rim.t, dot(y.p, rim.t)))
    for j in range(n):
        f = grid[j]
        normal = add(mul(y.e, f[1]), mul(y.f, f[2]))
        v = add(y.p, mul(normal, s))
        z = dot(v, rim.t)
        transverse = sub(v, mul(rim.t, z))
        rho = norm(transverse)
        offset = rho - s
        if side.local and abs(offset) < 0.5 * s:
            # Recover rho-s without subtracting nearly equal radii.
            dz = s * dot(normal, rim.t)
            offset = (norm2(center) + 2 * s * dot(center, normal) - dz * dz) / (rho + s)
        radial = mul(transverse, 1 / rho) if rho > 0 else (0.0, 0.0, 0.0)
        x = Point(z, rho, offset, radial, normal)
        _project(side, cache, x, f, 2 * m + 1, linear, weight / n)


@njit
def _axial(side, cache, panel, direction, gap, straight, bend):
    """Integrate along one side panel, which starts at path length gap from the rim."""
    rim = side.rim
    rule = side.rule
    b = side.b
    s = side.s
    curvature = geometry.bend(panel)
    stretch = 1 + s * curvature
    edge = min(side.a, (b - side.a) / 32)
    # Pending intervals (lo, h, depth), nearest the rim on top. Each split
    # replaces one entry by two a level deeper, so that 56 levels fit.
    stack = np.empty((58, 3))
    stack[0, 0] = 0.0
    stack[0, 1] = panel.length
    stack[0, 2] = 0.0
    top = 1
    while top > 0:
        top -= 1
        lo = stack[top, 0]
        h = stack[top, 1]
        depth = stack[top, 2]
        mid = lo + 0.5 * h
        split = 0.5 * h
        close = side.local and (straight or gap + mid <= 3.2 * b)
        distance = gap + mid
        if not close:
            y = at(panel, direction * mid)
            sine = norm(cross(y.t, rim.t))
            distance = max(
                norm(y.p) - b - s,
                abs(dot(y.p, rim.t)) - s * sine,
                abs(dot(y.p, y.t)) - b * sine,
            )
        corner = side.local and gap + lo == 0
        if corner and h > edge:
            split = edge
        if (
            (h > edge if corner else h * stretch > distance)
            or h * curvature > 0.8
            or h * side.k * stretch > 3
        ):
            if depth >= 56:
                raise ValueError("unresolved cap and side")
            stack[top, 0] = lo + split
            stack[top, 1] = h - split
            stack[top, 2] = depth + 1
            stack[top + 1, 0] = lo
            stack[top + 1, 1] = split
            stack[top + 1, 2] = depth + 1
            top += 2
            continue
        for i in range(rule.shape[1]):
            u = rule[0, i]
            weight = h * rule[1, i]
            if corner:
                # Grade the remaining weak endpoint singularity.
                weight *= 3 * u * u
                u = u * u * u
            z = lo + h * u
            linear = direction * (1 - 2 * z / panel.length)
            _sample(side, cache, at(panel, direction * z), gap + z, linear, weight, straight, bend)


@kernel
def cap_side(target, a, b, source, s, m, offset, k, order, rule, local, derivative, end):
    """Return moments of both target ends against every source side panel.

    target and source are panel tables, the cap spans radii a to b and
    the side has radius s and azimuthal order m. rule is the Gauss rule
    on [0, 1] with order+4 points. The result has one plane, or five with
    derivative unless local. Its rows are the seven shapes at the start
    then at the end, or only at the cut plane end=0 or 1 of a local
    interaction. Pass end=-1 for both.
    """
    nt = target.shape[0]
    ns = source.shape[0]
    if not (
        nt > 0
        and ns > 0
        and a > 0
        and b > a
        and s > 0
        and k >= 0
        and (end == -1 or (local and (end == 0 or end == 1)))
        and 0 <= m <= (WIDTH - 3) // 2
        and 4 <= order <= 20
    ):
        raise ValueError("invalid cap and side arguments")
    if (
        target.shape[1] != 16
        or source.shape[1] != 16
        or offset.shape[0] != 3
        or rule.shape != (2, order + 4)
    ):
        raise ValueError("invalid cap and side array dimensions")
    shift = read(offset)
    width = 2 * m + 2
    planes = 5 if derivative and not local else 1
    out = np.zeros((planes, 14 if end < 0 else 7, ns * width))
    cache = grids()
    moments = np.empty((planes, 7))
    field = np.empty(planes)
    profile = np.empty(7)
    for which in range(2):
        # A cut inside a path uses one rim against each half path.
        if end >= 0 and which != end:
            continue
        first = unpack(target[nt - 1 if which else 0])
        rim = at(first, first.length) if which else first.start
        origin = rim.p
        rim = Frame((0.0, 0.0, 0.0), rim.t, rim.e, rim.f)
        direction = -1 if local and which == 1 else 1
        current = rim
        gap = 0.0
        bend = 0.0
        for i in range(ns):
            j = i if direction > 0 else ns - 1 - i
            p = unpack(source[j])
            curvature = geometry.bend(p)
            if not (p.length > 0 and k * p.length < 1024 and s * curvature < 1):
                raise ValueError("invalid side panel")
            if local:
                # Propagate away from the exact shared rim in local
                # coordinates, including for very short graded panels.
                p = Panel(current, p.u, p.v, p.length, p.section)
                current = at(p, direction * p.length)
            else:
                p = shifted(p, mul(origin, -1.0))
                p = shifted(p, mul(shift, -1.0))
            bend = max(bend, curvature)
            side = CapSide(
                rim, a, b, s, k, m, order, rule, local, derivative,
                out, 7 * which if end < 0 else 0, j * width, moments, field, profile,
            )  # fmt: skip
            _axial(side, cache, p, direction, gap, local and bend == 0, bend)
            gap += p.length
    return out
