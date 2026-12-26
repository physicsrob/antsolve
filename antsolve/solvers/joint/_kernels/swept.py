"""Self interactions of swept circular panels that follow one centerline.

tube_matrix integrates the mixed current space of a conducting tube, with
the full wave kernel exp(-ikR)/(4 pi R). shell_gram integrates the real
kernel cos(kR)/(4 pi R), or its derivative with respect to the outer
radius, between two concentric charge sheets. The measure on each ring is
ds dphi/(2 pi), so only the separation changes with the radii.

Both use the same axial polynomials, parallel frames, graded near-contact
coordinates and relative-angle quadrature. Kernel values travel as a real
pair (real, imaginary), so the charge sheets never carry a zero imaginary
part through the angular sums. Every buffer is allocated once per call.
"""

from collections import namedtuple
from math import acosh, asinh, ceil, cos, cosh, hypot, pi, sin, sinh, sqrt

import numpy as np
from numba import njit

from . import kernel
from .geometry import Frame, Panel, add, at, bend, cross, dot, mul, norm, norm2, sub, unpack
from .projection import accumulate, add_block, project, projection, weights
from .rings import MAX_RING_NODES, WIDTH, fourier, grids, ring_grid, ring_nodes, separated

TUBE, SHELL, SLOPE = 0, 1, 2  # wave kernel, real kernel, its outer-radius derivative
ZERO = (0.0, 0.0, 0.0)
DEPTH = 96  # bisection levels between nonparallel panels
STACK = DEPTH + 4  # one pending half per level

# test and source are the two ring radii, a bounds both. q and fine are the
# (2, n) Gauss nodes and weights on [0, 1] of the base and raised order.
Rule = namedtuple("Rule", "m size extended boost a k test source spacing q fine")
Work = namedtuple("Work", "grids inner basis source harmonics moments angular block charge")
# gap is the intervening arclength from the end of q to the start of p.
# straight: every panel between them, inclusive, is straight.
Pair = namedtuple("Pair", "rule work kind p q gap straight same curvature")
# Per-panel path data, and the order, gaps and lines rows of one panel's pairs.
Route = namedtuple(
    "Route", "closed length section bent prefix suffix first_bend last_bend order gaps lines"
)


@njit
def _rule(m, test, source, k, q, fine):
    size = 2 * m + 1
    return Rule(
        m,
        size,
        size + 2,
        max(0, q.shape[1] - 8),
        max(test, source),
        k,
        test,
        source,
        abs(test - source),
        q,
        fine,
    )


@njit
def _work(block, stride):
    return Work(
        grids(),
        np.zeros((2, MAX_RING_NODES, WIDTH)),
        np.zeros(WIDTH),
        np.zeros((MAX_RING_NODES, 3)),
        np.zeros((2, WIDTH)),
        np.zeros((2, WIDTH, WIDTH)),
        np.zeros((1, WIDTH, WIDTH), dtype=np.complex128),
        np.zeros(block, dtype=np.complex128),
        np.zeros((stride, stride)),
    )


@njit
def _pair(rule, work, kind, p, q, gap, straight, same):
    return Pair(rule, work, kind, p, q, gap, straight, same, rule.a * max(bend(p), bend(q)))


@njit
def _check(m, gauss, fine):
    order = gauss.shape[1]
    if not (
        0 <= m
        and 2 * m + 3 <= WIDTH
        and 4 <= order <= 20
        and gauss.shape[0] == 2
        and fine.shape[0] == 2
        and fine.shape[1] == order + 6
    ):
        raise IndexError("invalid swept quadrature dimensions")


@njit
def _green(kind, k, d2, radial):
    """Real and imaginary kernel parts at squared distance d2.

    radial = d dot (d' with respect to the outer radius), d = test - source.
    """
    if not d2 > 0:
        raise ValueError("coincident surface points")
    d = sqrt(d2)
    value = 1 / (4 * pi * d)
    u = k * d
    if kind == TUBE:
        return value * cos(u), -value * sin(u)
    if kind == SLOPE:
        # d[cos(kR)/R]/dR = -(cos(kR) + kR sin(kR))/R².
        if k > 0:
            value *= cos(u) + u * sin(u)
        return -value * radial / d2, 0.0
    if k > 0:
        value *= cos(u)
    return value, 0.0


# Relative angle. Resolve the ridge at angle difference zero with
# delta = h sinh(u). Also bound phase variation on the last interval(s) at
# high m. The returned angular measure already includes 1/(2 pi).


@njit
def _ridge(rule, d):
    """Return h, the upper limit of u and its nominal interval."""
    h = d / rule.a
    if not h > 0:
        raise ValueError("unresolved angular separation")
    upper = asinh(pi / h)
    if not (upper > 0 and upper < 700):
        raise ValueError("unresolved angular separation")
    return h, upper, upper / ceil(upper / 1.35)


@njit
def _interval(rule, h, end, du):
    """Start of the interval ending at end. Each step lowers u by du or the
    angle by a fixed span, so at most a few hundred intervals reach zero."""
    start = max(0.0, end - du)
    delta = h * sinh(end)
    span = rule.fine.shape[1] / (rule.m + 1 + rule.k * rule.a)
    if delta - h * sinh(start) > span:
        start = asinh((delta - span) / h)
    if not start < end:
        raise ValueError("angular precision limit")
    return start


@njit
def _angle(rule, h, start, end, j):
    """Cosine, sine, squared chord on the larger ring and weight of node j."""
    length = end - start
    u = start + rule.fine[0, j] * length
    angle = h * sinh(u)
    weight = (h * length / (2 * pi)) * cosh(u) * rule.fine[1, j]
    z = 2 * rule.a * sin(angle / 2)
    return cos(angle), sin(angle), z * z, weight


@njit
def _harmonic(rule, kind, g, modes, base, c, chord2, weight):
    # R² = d² + (test-source)² + 4 test source sin²(delta/2).
    z = chord2 * min(rule.test, rule.source) / rule.a
    radial = rule.spacing + z / (2 * rule.a) if rule.spacing else z / rule.a
    re, im = _green(kind, rule.k, base + z, radial)
    re *= weight
    im *= weight
    g[0, 0] += re
    g[1, 0] += im
    g[0, 1] += c * re
    g[1, 1] += c * im
    last, now = 1.0, c
    for n in range(2, modes + 1):
        step = 2 * c * now - last
        g[0, n] += step * re
        g[1, n] += step * im
        last, now = now, step


@njit
def _coaxial(rule, work, kind, d, modes):
    """Cosine moments of the kernel between rings on one straight axis.

    There the two-angle kernel is a convolution. Pass squared chords on the
    larger ring to the scalar or wave kernel.
    """
    g = work.harmonics
    g[:] = 0.0
    a = rule.a
    base = d * d + rule.spacing * rule.spacing
    if d < 3 * a:
        h, end, du = _ridge(rule, hypot(d, rule.spacing))
        while end > 0:
            start = _interval(rule, h, end, du)
            for j in range(rule.fine.shape[1]):
                c, _, chord2, weight = _angle(rule, h, start, end, j)
                _harmonic(rule, kind, g, modes, base, c, chord2, 2 * weight)
            end = start
    else:
        n = max(
            rule.extended,
            rule.m + 3 + rule.boost + int(ceil(16 / asinh(d / (2 * a)) + 2 * rule.k * a)),
        )
        if n > MAX_RING_NODES:
            raise ValueError("ring sampling limit")
        grid = ring_grid(work.grids, n)
        for i in range(n):
            c = grid[i, 1]
            _harmonic(rule, kind, g, modes, base, c, 2 * a * a * (1 - c), 1 / n)


@njit
def _motion(rule, x, y, d, turn, ct, st, cs, ss):
    """d dot its derivative with respect to the outer radius, near contact."""
    # On one sheet, form the normal difference from the small displacement
    # already resolved by the angle rule.
    if rule.test == rule.source:
        return dot(d, turn) / rule.a
    if rule.test > rule.source:
        return dot(d, add(mul(x.e, ct), mul(x.f, st)))
    return -dot(d, add(mul(y.e, cs), mul(y.f, ss)))


@njit
def _near(rule, work, kind, x, y, d, curvature, count):
    """Add the Fourier moments of two nearly coincident rings to work.moments.

    The relative azimuth resolves the near-coincidence of the rings.
    Integrate the other angle on a periodic grid, projecting into the
    requested harmonics on both sides.
    """
    # The inner rim of a tight turn has longitudinal scale 1-a/R.
    # Increase the mean-angle rule to resolve this narrowing feature.
    n = 24 + 2 * rule.m + 2 * rule.boost
    if curvature > 0:
        if not curvature < 1:
            raise ValueError("tight bend limit")
        need = 2 * rule.m + 2 + (14 + rule.q.shape[1]) / acosh(1 / curvature)
        if not need <= MAX_RING_NODES:
            raise ValueError("tight bend limit")
        n = max(n, int(ceil(need)))
    if n > MAX_RING_NODES or count > WIDTH:
        raise ValueError("ring sampling limit")
    grid = ring_grid(work.grids, n)
    parts = 2 if kind == TUBE else 1
    inner, basis = work.inner, work.basis
    inner[:parts, :n, :count] = 0.0
    delta = sub(x.p, y.p)
    # The two panels share a transported frame at contact. Form the
    # difference before adding the small displacement around the ring.
    de = mul(sub(x.e, y.e), rule.test)
    df = mul(sub(x.f, y.f), rule.test)
    if rule.spacing:
        de = add(de, mul(y.e, rule.test - rule.source))
        df = add(df, mul(y.f, rule.test - rule.source))
    # At the inside of a turn the distance between points with the
    # same azimuth shrinks by h = 1-a/R. Keep the smallest peak at
    # least half the width used in the relative-angle substitution.
    ridge = hypot(d * min(1.0, 2 * (1 - curvature)), rule.spacing)
    h, end, du = _ridge(rule, ridge)
    while end > 0:
        start = _interval(rule, h, end, du)
        for node in range(rule.fine.shape[1]):
            c, s, chord2, weight = _angle(rule, h, start, end, node)
            lean = chord2 / (2 * rule.a)
            if rule.spacing:
                lean *= rule.source / rule.a
            for sine in (-s, s):
                u = add(de, sub(mul(y.e, lean), mul(y.f, rule.source * sine)))
                v = add(df, add(mul(y.f, lean), mul(y.e, rule.source * sine)))
                for i in range(n):
                    ct, st = grid[i, 1], grid[i, 2]
                    cs, ss = c * ct - sine * st, c * st + sine * ct
                    turn = add(mul(u, ct), mul(v, st))
                    point = add(delta, turn)
                    radial = 0.0
                    if kind == SLOPE:
                        radial = _motion(rule, x, y, point, turn, ct, st, cs, ss)
                    re, im = _green(kind, rule.k, norm2(point), radial)
                    re *= weight / n
                    fourier(basis, count, cs, ss)
                    for j in range(count):
                        inner[0, i, j] += basis[j] * re
                    if parts == 2:
                        im *= weight / n
                        for j in range(count):
                            inner[1, i, j] += basis[j] * im
        end = start
    g = work.moments
    for part in range(parts):
        for i in range(n):
            for a in range(count):
                value = grid[i, a]
                for b in range(count):
                    g[part, a, b] += value * inner[part, i, b]


@njit
def _sheets(rule, work, kind, x, y):
    """Add the real moments of two disjoint rings to work.moments[0].

    Their closest points can have unrelated azimuths. Use the same periodic
    grids as the free-space tube interactions.
    """
    order, size = rule.q.shape[1], rule.size
    nt = ring_nodes(x, y, rule.test, rule.source, rule.m, rule.k, order)
    ns = ring_nodes(y, x, rule.source, rule.test, rule.m, rule.k, order)
    if not (0 < nt <= MAX_RING_NODES and 0 < ns <= MAX_RING_NODES):
        raise ValueError("ring sampling limit")
    t, s = ring_grid(work.grids, nt), ring_grid(work.grids, ns)
    normal, inner, g = work.source, work.basis, work.moments
    for j in range(ns):
        for axis in range(3):
            normal[j, axis] = y.e[axis] * s[j, 1] + y.f[axis] * s[j, 2]
    delta = sub(x.p, y.p)
    scale = 1.0 / (nt * ns)
    # Only the outer sheet moves, on either or both sides.
    moving = rule.source >= rule.test
    for i in range(nt):
        u = add(mul(x.e, t[i, 1]), mul(x.f, t[i, 2]))
        point = add(delta, mul(u, rule.test))
        if rule.test < rule.source:
            u = ZERO
        inner[:size] = 0.0
        for j in range(ns):
            v = (normal[j, 0], normal[j, 1], normal[j, 2])
            d = sub(point, mul(v, rule.source))
            radial = 0.0
            if kind == SLOPE:
                radial = dot(d, sub(u, v)) if moving else dot(d, u)
            value = scale * _green(kind, rule.k, norm2(d), radial)[0]
            for b in range(size):
                inner[b] += s[j, b] * value
        for a in range(size):
            for b in range(size):
                g[0, a, b] += t[i, a] * inner[b]


@njit
def _charge(pair, i, j, w, g):
    # Fourier modes are constant in s. The additional linear mean on
    # each panel requires the first and mixed moments of the overlap.
    out, size = pair.work.charge, pair.rule.size
    out[i, j] += w[0][2][2] * g
    if i == 0:
        out[size, j] += w[1] * g
    if j == 0:
        out[i, size] += w[2] * g
    if i == 0 and j == 0:
        out[size, size] += w[3] * g


@njit
def _straight(pair, d, w):
    """Rings at axial distance d on one straight axis."""
    rule, work = pair.rule, pair.work
    g, size = work.harmonics, rule.size
    if pair.kind != TUBE:
        _coaxial(rule, work, pair.kind, d, rule.m)
        _charge(pair, 0, 0, w, g[0, 0])
        for i in range(1, size):
            _charge(pair, i, i, w, 0.5 * g[0, (i + 1) // 2])
        return
    _coaxial(rule, work, TUBE, d, rule.m + 1)
    mean = complex(g[0, 0], g[1, 0])
    add_block(0, 0, size, size, w, mean, mean, 0j, 0j, complex(g[0, 1], g[1, 1]), work.block)
    for i in range(1, size):
        n = (i + 1) // 2
        axial = 0.5 * complex(g[0, n], g[1, n])
        hoop = 0.25 * complex(g[0, n - 1] + g[0, n + 1], g[1, n - 1] + g[1, n + 1])
        add_block(i, i, size, size, w, axial, axial, 0j, 0j, hoop, work.block)


@njit
def _general(pair, x, y, w, local):
    """Rings with frames x and y in general position."""
    rule, work, p, q = pair.rule, pair.work, pair.p, pair.q
    tube = pair.kind == TUBE
    size = rule.size
    count = rule.extended if tube else size
    g = work.moments
    g[:, :count, :count] = 0.0
    d = norm(sub(x.p, y.p))
    # A return leg a few radii away is disjoint. Its closest points can
    # be at unrelated azimuths, so never assume a shared frame there.
    close = local and d < 3.2 * rule.a
    if close:
        _near(rule, work, pair.kind, x, y, d, pair.curvature, count)
    if not tube:
        if not close:
            _sheets(rule, work, pair.kind, x, y)
        for i in range(size):
            for j in range(size):
                _charge(pair, i, j, w, g[0, i, j])
        return
    z, a = work.angular, rule.a
    if close:
        for i in range(count):
            for j in range(count):
                z[0, i, j] = complex(g[0, i, j], g[1, i, j])
    else:
        z[0, :count, :count] = 0.0
        separated(work.grids, x, y, a, a, rule.m, rule.m, rule.k, rule.q.shape[1], False, z)
    accumulate(z[0], x, y, a * p.u, a * p.v, a * q.u, a * q.v, size, size, w, work.block)


# Axial separation on one side of zero. Sixth-power grading resolves the
# log singularity. Subdivide large length/radius ratios.


@njit
def _axial_step(rule, x, y, scale, singular):
    """Return whether the next interval from x toward y is graded, and its end."""
    # Resolve the logarithm also on intervals starting close to zero. The
    # graded interval ends at scale, so it occurs at most once.
    if singular and (x == 0.0 or (x < scale and y > 2.8 * x)):
        return True, min(y, scale)
    h = min(y - x, 1.8 * max(scale, x))
    if rule.k > 0:
        h = min(h, rule.q.shape[1] / rule.k)
    if not x + h > x:
        raise ValueError("unresolved axial interval")
    return False, x + h


@njit
def _axial_node(rule, graded, x, end, i):
    if not graded:
        h = end - x
        return x + h * rule.q[0, i], h * rule.q[1, i]
    start = 0.0 if x == 0.0 else (x / end) ** (1 / 6)
    t = start + (1 - start) * rule.fine[0, i]
    jac = end * t * t * t * t * t
    return t * jac, 6 * jac * rule.fine[1, i] * (1 - start)


@njit
def _convolution(pair, arc):
    """Same-axis conductors, parallel legs and individual circular sections.

    At fixed z = d0 + s - sign*t the kernel is constant along the overlap.
    Integrate both polynomial factors there exactly, including covariance.
    """
    rule, p, q = pair.rule, pair.p, pair.q
    x, y = p.start, q.start
    local = arc or pair.straight
    sign = 1.0 if local or dot(x.t, y.t) > 0 else -1.0
    # Use arclength for contiguous pieces. Their origins can be many
    # metres from a millimetre-scale rim and need not subtract exactly.
    if local:
        d0 = 0.0 if pair.same else pair.gap + q.length
    else:
        d0 = dot(sub(x.p, y.p), x.t)
    offset = sub(sub(x.p, y.p), mul(x.t, d0))
    # Between distinct layers the nearest axial feature has the
    # width of the radial gap, with no singularity at zero.
    if local:
        scale = rule.spacing if rule.spacing else rule.a
    else:
        scale = max(0.0, norm(offset) - (rule.test + rule.source))
    singular = local and not rule.spacing
    delta = sign * q.length
    ends = np.sort(np.array([d0, d0 + p.length, d0 - delta, d0 + p.length - delta, 0.0]))
    origin = Frame(ZERO, y.t, y.e, y.f)
    section = Panel(origin, q.u, q.v, q.length, q.section)
    for i in range(4):
        lo, hi = ends[i], ends[i + 1]
        if hi <= lo or hi <= d0 - max(0.0, delta) or lo >= d0 + p.length - min(0.0, delta):
            continue
        direction = -1.0 if hi <= 0 else 1.0
        v0, v1 = min(abs(lo), abs(hi)), max(abs(lo), abs(hi))
        while v0 < v1:
            graded, end = _axial_step(rule, v0, v1, scale, singular)
            for node in range(rule.fine.shape[1] if graded else rule.q.shape[1]):
                v, weight = _axial_node(rule, graded, v0, end, node)
                z = direction * v
                shift = z - d0
                left = max(0.0, shift + min(0.0, delta))
                right = min(p.length, shift + max(0.0, delta))
                if right <= left:
                    continue
                h, center = right - left, (left + right) / 2
                w = weights(
                    weight * h, center / p.length, (center - shift) / delta, h / p.length, h / delta
                )
                if pair.straight:
                    _straight(pair, v, w)
                elif arc:
                    _general(pair, at(section, z), origin, w, True)
                else:
                    _general(pair, Frame(add(offset, mul(x.t, z)), x.t, x.e, x.f), origin, w, False)
            v0 = end


@njit
def _triangle(pair, a, b, ds, dt, u, weight):
    rule = pair.rule
    for j in range(rule.q.shape[1]):
        v = u * rule.q[0, j]
        for swap in (False, True):
            s = ds * (v if swap else u)
            t = dt * (u if swap else v)
            w = weights(weight * rule.q[1, j], s / pair.p.length, 1 - t / pair.q.length)
            _general(pair, at(a, s), at(b, -t), w, s + t <= 3.2 * rule.a)


@njit
def _corner(pair, a, b, ds, dt):
    """Different sections meeting at a common rim.

    A triangular Duffy split and a cubic radial coordinate regularize the
    remaining x log(x). Both coordinates are distances FROM the rim. This
    avoids subtracting nearly identical points to evaluate the most
    singular samples.
    """
    rule = pair.rule
    if rule.spacing:
        span = ds + dt
        z0 = 0.0
        while z0 < span:
            _, end = _axial_step(rule, z0, span, rule.spacing, False)
            for i in range(rule.q.shape[1]):
                z, weight = _axial_node(rule, False, z0, end, i)
                u = z / span
                _triangle(pair, a, b, ds, dt, u, weight * u * ds * dt / span)
            z0 = end
    else:
        for i in range(rule.fine.shape[1]):
            x = rule.fine[0, i]
            u = x * x * x
            _triangle(pair, a, b, ds, dt, u, 3 * x * x * u * rule.fine[1, i] * ds * dt)


@njit
def _push(stack, top, s0, ds, t0, dt, depth):
    if top >= stack.shape[0]:
        raise ValueError("unresolved panel separation")
    stack[top, 0] = s0
    stack[top, 1] = ds
    stack[top, 2] = t0
    stack[top, 3] = dt
    stack[top, 4] = depth
    return top + 1


@njit
def _oblique(pair, a, b):
    """Nonparallel pieces, a forward from the rim and b backward from it.

    Bisect toward close endpoints, and compare remote portions of the path
    against surface clearance, not just axis distance. The stack holds one
    pending half for each of the bounded levels.
    """
    rule, gap = pair.rule, pair.gap
    order = rule.q.shape[1]
    stack = np.empty((STACK, 5))
    top = _push(stack, 0, 0.0, pair.p.length, 0.0, pair.q.length, 0.0)
    while top > 0:
        top -= 1
        s0, ds, t0, dt = stack[top, 0], stack[top, 1], stack[top, 2], stack[top, 3]
        depth = stack[top, 4]
        if depth > DEPTH:
            raise ValueError("unresolved panel separation")
        x, y = at(a, s0 + ds / 2), at(b, -t0 - dt / 2)
        mid = sub(x.p, y.p)
        distance = norm(mid)
        if gap + s0 + t0 + (ds + dt) / 2 > 3.2 * rule.a:
            off = rule.a * norm(cross(x.t, y.t))
            distance = max(
                distance - 2 * rule.a, abs(dot(mid, x.t)) - off, abs(dot(mid, y.t)) - off
            )
        if ds + dt > 1.20 * distance or (ds + dt) * rule.k > order:
            if (
                gap == 0
                and s0 == 0
                and t0 == 0
                and ds + dt < 6 * rule.a
                and max(ds, dt) < 4 * min(ds, dt)
            ):
                _corner(pair, a, b, ds, dt)
            elif ds >= dt:  # the half pushed last is integrated first
                top = _push(stack, top, s0 + ds / 2, ds / 2, t0, dt, depth + 1)
                top = _push(stack, top, s0, ds / 2, t0, dt, depth + 1)
            else:
                top = _push(stack, top, s0, ds, t0 + dt / 2, dt / 2, depth + 1)
                top = _push(stack, top, s0, ds, t0, dt / 2, depth + 1)
            continue
        for i in range(order):
            s = s0 + ds * rule.q[0, i]
            test = at(a, s)
            for j in range(order):
                t = t0 + dt * rule.q[0, j]
                w = weights(
                    ds * dt * rule.q[1, i] * rule.q[1, j], s / pair.p.length, 1 - t / pair.q.length
                )
                _general(pair, test, at(b, -t), w, gap + s + t <= 3.2 * rule.a)


@njit
def _integrate(pair):
    """Add one panel pair to work.block (tube) or work.charge (sheets)."""
    p, q = pair.p, pair.q
    if p.section == q.section and bend(p) != 0:
        _convolution(pair, True)
        return
    x, y = p.start, q.start
    if pair.straight or (
        bend(p) == 0 and bend(q) == 0 and min(norm2(sub(x.t, y.t)), norm2(add(x.t, y.t))) < 1e-26
    ):
        _convolution(pair, False)
        return
    rim = Frame(ZERO, x.t, x.e, x.f)
    if pair.gap != 0:
        end = at(q, q.length)
        rim = Frame(sub(end.p, x.p), end.t, end.e, end.f)
    a = Panel(Frame(ZERO, x.t, x.e, x.f), p.u, p.v, p.length, p.section)
    _oblique(pair, a, Panel(rim, q.u, q.v, q.length, q.section))


@njit
def _route(panels, a, k, closed):
    """Validate the panel table and prepare the pair traversal.

    Everything here is linear in the panel count, including the order, gaps
    and lines buffers that _row refills for one panel at a time.
    """
    n = panels.shape[0]
    if n < 1 or panels.shape[1] != 16:
        raise IndexError("invalid swept panel table")
    length, section = np.empty(n), np.empty(n)
    bent = np.empty(n, dtype=np.bool_)
    for i in range(n):
        panel = unpack(panels[i])
        if not (panel.length > 0 and panel.length * k < 1024 and a * bend(panel) < 1):
            raise ValueError("invalid swept panel")
        length[i], section[i], bent[i] = panel.length, panel.section, bend(panel) != 0
    # For a closed tube each pair has two possible intervening arcs.
    # Sum from the cut in both directions so a small gap across it never
    # involves subtracting two large path lengths. Include both panels
    # when testing whether the route lies on one straight axis.
    prefix, suffix = np.zeros(n + 1), np.zeros(n + 1)
    first_bend, last_bend = n, -1
    if closed:
        for i in range(n):
            prefix[i + 1] = prefix[i] + length[i]
            suffix[n - i - 1] = suffix[n - i] + length[n - i - 1]
            if bent[i]:
                first_bend = min(first_bend, i)
                last_bend = i
    order = np.empty((n, 2), dtype=np.int64)
    gaps = np.empty(n)
    lines = np.empty(n, dtype=np.bool_)
    return Route(
        closed, length, section, bent, prefix, suffix, first_bend, last_bend, order, gaps, lines
    )


@njit
def _row(route, i):
    """Fill the first i+1 rows of route.order, gaps and lines for panel i.

    They hold the (test, source) panel indices of the pairs of i with
    j = i, ..., 0, the gap from the end of the source to the start of the
    test panel and whether that route is straight.
    """
    straight = True
    gap = 0.0
    for j in range(i, -1, -1):
        row = i - j
        straight = straight and not route.bent[j]
        # Preserve the exact overlap convolution within each section.
        # Otherwise orient the shorter gap from source to test, even
        # when it crosses the cut. A shared ring then has gap == 0.
        across = route.suffix[i + 1] + route.prefix[j]
        if route.closed and route.section[i] != route.section[j] and across < gap:
            route.order[row, 0], route.order[row, 1] = j, i
            route.gaps[row] = across
            route.lines[row] = j < route.first_bend and i > route.last_bend
        else:
            route.order[row, 0], route.order[row, 1] = i, j
            route.gaps[row], route.lines[row] = gap, straight
        if j < i:
            gap += route.length[j]


@kernel
def tube_matrix(panels, a, k, m, gauss, fine, unknowns, rv, cv, vv, rd, cd, vd, closed):
    """Return the unscaled (unknowns, unknowns) complex128 interaction matrix.

    Swept circular panels retain the full mixed current space at joins and
    smooth turns, including the quadratic mean axial correction. panels is
    the (n, 16) float64 table, gauss and fine are (2, order) and
    (2, order+6) rules on [0, 1], and the two triplet sets lift the global
    unknowns to panel currents and charges.
    """
    _check(m, gauss, fine)
    if not (a > 0 and k > 0):
        raise ValueError("invalid tube radius or wavenumber")
    if not 2 * k * a < MAX_RING_NODES - 40:
        raise ValueError("electrically large tube")
    route = _route(panels, a, k, closed)
    order, gaps, lines = route.order, route.gaps, route.lines
    lift = projection(panels.shape[0], unknowns, m, rv, cv, vv, rd, cd, vd)
    rule = _rule(m, a, a, k, gauss, fine)
    nv, nd = 3 * rule.size + 1, rule.size + 1
    work = _work(nv * nv + nd * nd, 0)
    out = np.zeros((unknowns, unknowns), dtype=np.complex128)
    for head in range(panels.shape[0]):
        _row(route, head)
        for index in range(head + 1):
            i, j = order[index, 0], order[index, 1]
            work.block[:] = 0.0
            p, q = unpack(panels[i]), unpack(panels[j])
            _integrate(_pair(rule, work, TUBE, p, q, gaps[index], lines[index], i == j))
            project(lift, i, lift, j, work.block, out, True)
    return out


@kernel
def shell_gram(panels, a, b, m, k, gauss, fine, derivative, closed):
    """Return the symmetric float64 Gram matrix of two charge sheets.

    The sheets of radius a < b follow the (n, 16) panel table. Order the
    inner sheet first, each panel-major with 2m+1 real Fourier modes and
    the linear mean. With derivative, differentiate with respect to b.
    """
    _check(m, gauss, fine)
    if not (a > 0 and b > a and k >= 0):
        raise ValueError("invalid shell radii or wavenumber")
    if not 2 * k * b < MAX_RING_NODES - 40:
        raise ValueError("electrically large shell")
    route = _route(panels, b, k, closed)
    order, gaps, lines = route.order, route.gaps, route.lines
    n = panels.shape[0]
    stride = 2 * m + 2
    work = _work(0, stride)
    block = work.charge
    radii = (a, b)
    kind = SLOPE if derivative else SHELL
    out = np.zeros((2 * n * stride, 2 * n * stride))
    for head in range(n):
        _row(route, head)
        for index in range(head + 1):
            i, j = order[index, 0], order[index, 1]
            p, q = unpack(panels[i]), unpack(panels[j])
            for x in range(2):
                for y in range(2):
                    # The inner sheet is fixed, and one panel needs one triangle.
                    if (derivative and x == 0 and y == 0) or (i == j and x > y):
                        continue
                    rule = _rule(m, radii[x], radii[y], k, gauss, fine)
                    block[:] = 0.0
                    _integrate(_pair(rule, work, kind, p, q, gaps[index], lines[index], i == j))
                    row, col = (x * n + i) * stride, (y * n + j) * stride
                    for u in range(stride):
                        for v in range(stride):
                            value = block[u, v]
                            if row == col:
                                value = 0.5 * (value + block[v, u])
                            out[row + u, col + v] = value
                            out[col + v, row + u] = value
    return out
