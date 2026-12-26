"""Charge on two distinct annular end faces.

The end charge is axisymmetric, even when the two end planes are skew.
Integrate the source angle first at each target point.
"""

from collections import namedtuple
from math import asinh, ceil, copysign, cos, expm1, hypot, inf, log, log1p, pi, sin, sqrt

import numpy as np
from numba import njit

from . import caps, kernel
from .geometry import add, at, cross, dot, mul, norm, norm2, read, sub, unpack
from .rings import grids, ring_count, ring_grid

Annulus = namedtuple("Annulus", "frame a b")
# One target end x against one source end y, delta from y to x. The last
# five members are work buffers reused by every quadrature point.
Pair = namedtuple(
    "Pair",
    "x y delta k order radial angular derivative local target source rows field profile",
)

# A graded segment has at most ceil(100/3.6) cells towards each of its ends.
_CELLS = 28


@njit
def _segment(lo, hi, left, right, rule, nodes, count):
    """Append nodes and weights on [lo, hi] to nodes[:, count:]. Return the new count.

    Logarithmic nodes at each end resolve the nearest shape pole, at
    distance 1/64, and the peak from a nearby ring if it is narrower.
    """
    if hi <= lo:
        return count
    for reverse in (False, True):
        scale = min(1 / 64, right if reverse else left)
        if not scale > 0:
            raise ValueError("cap radial resolution")
        span = log1p((hi - lo) / (2 * scale))
        if not (span > 0 and span < 100):
            raise ValueError("cap radial resolution")
        cells = int(ceil(span / 3.6))
        step = span / cells
        if count + cells * rule.shape[1] > nodes.shape[1]:
            raise ValueError("cap radial resolution")
        for i in range(cells):
            for j in range(rule.shape[1]):
                u = scale * expm1(step * (i + rule[0, j]))
                nodes[0, count] = hi - u if reverse else lo + u
                nodes[1, count] = (scale + u) * step * rule[1, j]
                count += 1
    return count


@njit
def _radii(t, height, rule, nodes):
    """Fill nodes for the source radius and return their number.

    When the target projects onto this annulus, split at its projection.
    Changes of integration coordinates never change the physical velocity.
    """
    if height >= 1:
        return _segment(0.0, 1.0, 1.0, 1.0, rule, nodes, 0)
    cut = min(max(t, 0.0), 1.0)
    scale = hypot(t - cut, height)
    count = _segment(0.0, cut, 1.0, scale, rule, nodes, 0)
    return _segment(cut, 1.0, scale, 1.0, rule, nodes, count)


@njit
def _ring(cache, d2, product, radius, k, order, derivative):
    """Ring average (value, distance, scale) as in caps.ring, at any phase."""
    if k * sqrt(d2 + 4 * product) <= 1:
        return caps.ring(d2, product, k)
    # Beyond the near-ring series use periodic quadrature. The
    # imaginary angle of the closest singularity sets the grid size.
    alpha = 2 * asinh(0.5 * sqrt(d2 / product)) if product > 0 else inf
    grid = ring_grid(cache, ring_count(alpha, radius, 0, k, order + 8))
    n = grid.shape[0]
    value = 0.0
    distance = 0.0
    scale = 0.0
    for i in range(n):
        chord = 2 * product * (1 - grid[i, 1])
        r2 = d2 + chord
        r = sqrt(r2)
        arg = k * r
        c = cos(arg)
        w = 1 / (4 * pi * n * r)
        value += w * c
        if derivative:
            h = -w * (c + arg * sin(arg)) / r2
            distance += h * d2
            scale += h * chord
    return value, distance, scale


@njit
def _point(pair, cache, t, u, weight, coaxial, rows):
    """Add the source moments seen from the target point at radius t along u."""
    x = pair.x
    y = pair.y
    axis = y.frame.t
    dx = (x.b - x.a) * t
    dy = y.b - y.a
    p = add(pair.delta, mul(u, x.a + dx))
    z = dot(pair.delta if coaxial else p, axis)
    lateral = sub(p, mul(axis, z))
    rho = x.a + dx if coaxial else norm(lateral)
    radial_unit = mul(lateral, 1 / rho) if rho > 0 else (0.0, 0.0, 0.0)
    shift = (x.a - y.a) + dx if coaxial else rho - y.a
    nodes = pair.source
    field = pair.field
    profile = pair.profile
    for i in range(_radii(shift / dy, abs(z) / dy, pair.radial, nodes)):
        v = nodes[0, i]
        dr = shift - dy * v
        s = y.a + dy * v
        d2 = z * z + dr * dr
        value, distance, scale = _ring(cache, d2, rho * s, y.b, pair.k, pair.order, pair.derivative)
        if not pair.derivative:
            field[0] = value
        else:
            # The minimum squared distance is z²+(rho-s)². The second
            # ring argument rho*s supplies the remaining radial derivative.
            h = distance / d2
            if pair.local and coaxial:
                field[0] = h * dr * (t - v) + 0.5 * scale * (t / rho + v / s)
            else:
                gr = h * dr + 0.5 * scale / rho if rho > 0 else 0.0
                gs = -h * dr + 0.5 * scale / s
                grad = mul(axis, h * z)
                if not coaxial:
                    grad = add(grad, mul(radial_unit, gr))
                b = t * (gr if coaxial else dot(grad, u))
                if pair.local:
                    field[0] = b + v * gs
                else:
                    field[0] = grad[0]
                    field[1] = grad[1]
                    field[2] = grad[2]
                    field[3] = b
                    field[4] = v * gs
        caps.shapes(v, profile)
        for c in range(rows.shape[0]):
            scaled = weight * nodes[1, i] * field[c]
            for j in range(7):
                rows[c, j] += scaled * profile[j]


@njit
def _unit(frame, phi):
    return add(mul(frame.e, cos(phi)), mul(frame.f, sin(phi)))


@njit
def _angles(pair, cache, t, rows):
    """Integrate one target circle by bisection of its azimuth.

    A rotation about the source axis preserves its field. In axes turning
    with the test point, its speed is bounded by transverse offset plus
    the difference of angular velocities times radius. This avoids excess
    subdivision on nearly coaxial rings.
    """
    x = pair.x
    y = pair.y
    axis = y.frame.t
    rule = pair.angular
    r = x.a + (x.b - x.a) * t
    sign = 1.0 if dot(x.frame.t, axis) > 0 else -1.0
    speed = norm(cross(pair.delta, axis)) + r * norm(sub(x.frame.t, mul(axis, sign)))
    # Visit the arcs from left to right. The current one is number index
    # of the 2^depth equal arcs at its level.
    span = 2 * pi
    depth = 0
    index = 0
    while True:
        mid = (index + 0.5) * span
        p = add(pair.delta, mul(_unit(x.frame, mid), r))
        z = dot(p, axis)
        rho = norm(sub(p, mul(axis, z)))
        gap = hypot(z, min(abs(rho - y.a), abs(rho - y.b)))
        if span * min(speed, r) > 1.2 * gap or span > 0.5 * pi:
            if depth == 20:
                raise ValueError("cap angular resolution")
            span *= 0.5
            depth += 1
            index *= 2
            continue
        for j in range(rule.shape[1]):
            phi = mid + span * (rule[0, j] - 0.5)
            _point(pair, cache, t, _unit(x.frame, phi), rule[1, j] * span / (2 * pi), False, rows)
        while index & 1:  # a finished second half completes its parent
            index >>= 1
            depth -= 1
            span *= 2
        if depth == 0:
            return
        index += 1


@njit
def _run(pair, cache, out, row, col):
    """Add one 7 by 7 block per derivative plane at out[:, row:, col:]."""
    x = pair.x
    y = pair.y
    delta = pair.delta
    tx = x.frame.t
    ty = y.frame.t
    rule = pair.radial
    nodes = pair.target
    z = dot(delta, ty)
    parallel = norm2(cross(tx, ty)) < 1e-28
    lateral = norm(sub(delta, mul(ty, z)))
    distance = norm(delta)
    coaxial = parallel and lateral <= 1e-14 * distance
    if coaxial and z == 0:
        raise ValueError("coincident caps")
    n = 0
    if not coaxial and distance > 1.5 * (x.b + y.b):
        n = ring_count(log((distance - y.b) / x.b), x.b, 0, pair.k, pair.order + 8)

    # Nodes in the target radius.
    w = x.b - x.a
    count = 0
    if parallel and abs(z) < w:
        # A target circle first or last crosses a projected source rim
        # at the difference or sum of its radius and the axis offset.
        cuts = np.array(
            [0.0, 1.0, abs(lateral - y.a), lateral + y.a, abs(lateral - y.b), lateral + y.b]
        )
        for i in range(2, 6):
            cuts[i] = min(max((cuts[i] - x.a) / w, 0.0), 1.0)
        cuts.sort()
        gap = hypot(z, max(0.0, lateral - x.b - y.b)) / w
        for i in range(1, 6):
            count = _segment(cuts[i - 1], cuts[i], gap, gap, rule, nodes, count)
    elif not parallel and distance < x.b + y.b + w:
        # An oblique source rim can approach an interior target circle.
        # Split at the radial projection of its nearest point to the
        # target plane. Either outside edge may instead be closest.
        height = dot(delta, tx)
        sine = norm(cross(tx, ty))
        above = abs(height) - y.b * sine
        gap = max(distance - x.b - y.b, above, abs(z) - x.b * sine, 1e-8 * w) / w
        cut = 1.0
        if above > 0 and above < w:
            u = mul(sub(tx, mul(ty, dot(tx, ty))), copysign(y.b, height) / sine)
            d = sub(u, delta)
            r = norm(sub(d, mul(tx, dot(d, tx))))
            cut = min(max((r - x.a) / w, 0.0), 1.0)
        count = _segment(0.0, cut, gap, gap, rule, nodes, count)
        count = _segment(cut, 1.0, gap, gap, rule, nodes, count)
    else:
        count = _segment(0.0, 1.0, 1.0, 1.0, rule, nodes, count)

    rows = pair.rows
    profile = np.empty(7)
    for i in range(count):
        t = nodes[0, i]
        rows[:] = 0.0
        if coaxial:
            _point(pair, cache, t, x.frame.e, 1.0, True, rows)
        elif n:
            for j in range(n):
                _point(pair, cache, t, _unit(x.frame, 2 * pi * j / n), 1.0 / n, False, rows)
        else:
            _angles(pair, cache, t, rows)
        caps.shapes(t, profile)
        for c in range(rows.shape[0]):
            for r in range(7):
                scaled = x.a * y.a * nodes[1, i] * profile[r]
                for s in range(7):
                    out[c, row + r, col + s] += scaled * rows[c, s]


@njit
def _end(panels, a, b, which):
    panel = unpack(panels[which])
    return Annulus(at(panel, panel.length) if which else panel.start, a, b)


@kernel
def cap_pair(x, a, b, y, r, s, offset, k, order, radial, angular, derivative, local):
    """Return moments between the ends of a target and a source tube.

    x and y hold the first and last panel of each tube, with cap radii
    from a to b and from r to s. radial and angular are Gauss rules on
    [0, 1] of order+12 and order+4 points. The result has one 14 by 14
    plane, or five with derivative. The seven shapes at the start come
    first. local leaves the single 7 by 7 block of start against end.
    """
    if not (a > 0 and b > a and r > 0 and s > r and k >= 0 and 4 <= order <= 20):
        raise ValueError("invalid cap pair arguments")
    if (
        x.shape != (2, 16)
        or y.shape != (2, 16)
        or offset.shape[0] != 3
        or radial.shape != (2, order + 12)
        or angular.shape != (2, order + 4)
    ):
        raise ValueError("invalid cap pair array dimensions")
    shift = read(offset)
    planes = 5 if derivative and not local else 1
    size = 7 if local else 14
    out = np.zeros((planes, size, size))
    cache = grids()
    # The target radius has at most five segments and the source two.
    m = radial.shape[1]
    target = np.empty((2, 5 * 2 * _CELLS * m))
    source = np.empty((2, 2 * 2 * _CELLS * m))
    rows = np.empty((planes, 7))
    field = np.empty(planes)
    profile = np.empty(7)
    for i in range(1 if local else 2):
        p = _end(x, a, b, i)
        for j in range(1 if local else 0, 2):
            q = _end(y, r, s, j)
            d = add(sub(p.frame.p, q.frame.p), shift)
            pair = Pair(
                p, q, d, k, order, radial, angular, derivative, local,
                target, source, rows, field, profile,
            )  # fmt: skip
            _run(pair, cache, out, 0 if local else 7 * i, 0 if local else 7 * j)
    return out
