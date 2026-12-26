"""Adaptive axial quadrature for two panels on disjoint circular paths.

Every axial sample integrates the angular kernel between the two rings at
the supplied frames. The sheet Gram and the tube reactions share this
integration and differ only in how they weight the angular moments.
Time convention exp(+i omega t).
"""

import numpy as np
from numba import njit

from . import kernel
from .geometry import Frame, add, at, bend, cross, dot, mul, norm, norm2, read, shifted, sub, unpack
from .projection import accumulate, project, projection, weights
from .rings import WIDTH, grids, lift, separated

MAX_ORDER = (WIDTH - 3) // 2  # one extra angular mode is kept for the frame
MAX_DEPTH = 48
MAX_LEAVES = 32768
MAX_STEPS = 4096
# A split leaves at most three siblings pending on each level.
STACK_ROWS = 4 * (MAX_DEPTH + 2)


@njit
def _angular(x, y, a, b, k, order, cache, g):
    """Fill g with the ring moments of G, or of its three translation slopes."""
    g[:] = 0.0
    mt, ms = (g.shape[1] - 3) // 2, (g.shape[2] - 3) // 2
    separated(cache, x, y, a, b, mt, ms, k, order, g.shape[0] == 3, g)


def _integrator(sample):
    """Compile the axial integration around one compiled sample function.

    The result calls sample(state, x, y, weights, g) at every axial node of
    the pair. Binding sample here makes it a direct call, so the cached
    entry points hold no reference to a live dispatcher object.
    """

    @njit
    def parallel(state, p, q, a, b, k, order, rule, cache, g):
        # On parallel axes the kernel depends only on the signed axial
        # separation z=d0+s-sign*t. Integrate all axial polynomials exactly
        # along each overlap, including the product of two quadratic bubbles.
        x, y = p.start, q.start
        d = sub(x.p, y.p)
        d0 = dot(d, x.t)
        transverse = sub(d, mul(x.t, d0))
        y = Frame((0.0, 0.0, 0.0), y.t, y.e, y.f)
        gap = norm(transverse) - (a + b)
        delta = q.length if dot(x.t, y.t) > 0 else -q.length
        ends = np.array([d0, d0 + p.length, d0 - delta, d0 + p.length - delta, 0.0])
        ends.sort()
        for i in range(4):
            lo, hi = ends[i], ends[i + 1]
            mid = (lo + hi) * 0.5 - d0
            if hi <= lo or mid + max(0.0, delta) <= 0 or mid + min(0.0, delta) >= p.length:
                continue
            sign = -1.0 if hi <= 0 else 1.0
            u, v = min(abs(lo), abs(hi)), max(abs(lo), abs(hi))
            steps = 0
            while u < v:
                # Resolve both a narrow gap and oscillations at high k.
                step = min(v - u, 1.25 * max(gap, u))
                if k > 0:
                    step = min(step, 3 / k)
                steps += 1
                if not u + step > u or steps > MAX_STEPS:
                    raise ValueError("unresolved parallel axes")
                for j in range(rule.shape[1]):
                    z = sign * (u + step * rule[0, j])
                    shift = z - d0
                    left = max(0.0, shift + min(0.0, delta))
                    right = min(p.length, shift + max(0.0, delta))
                    if right <= left:
                        continue
                    h, center = right - left, (left + right) * 0.5
                    w = weights(
                        step * rule[1, j] * h,
                        center / p.length,
                        (center - shift) / delta,
                        h / p.length,
                        h / delta,
                    )
                    test = Frame(add(transverse, mul(x.t, z)), x.t, x.e, x.f)
                    _angular(test, y, a, b, k, order, cache, g)
                    sample(state, test, y, w, g)
                u += step

    @njit
    def general(state, p, q, a, b, k, order, rule, cache, g, stack):
        # Bound the sweep of each physical point, accounting for the longer
        # path on the outside of a bend. Subdivide only unresolved directions.
        # Each stack row is a pending cell (s, ds, t, dt, depth), visited depth
        # first in the order of the recursive bisection.
        bend_p, bend_q = bend(p), bend(q)
        stack[0, 0], stack[0, 1] = 0.0, p.length
        stack[0, 2], stack[0, 3] = 0.0, q.length
        stack[0, 4] = 0.0
        top = 1
        leaves = 0
        while top > 0:
            top -= 1
            s, ds, t, dt = stack[top, 0], stack[top, 1], stack[top, 2], stack[top, 3]
            depth = stack[top, 4]
            x, y = at(p, s + 0.5 * ds), at(q, t + 0.5 * dt)
            d = sub(x.p, y.p)
            sine = norm(cross(x.t, y.t))
            gap = max(norm(d) - a - b, abs(dot(d, x.t)) - b * sine, abs(dot(d, y.t)) - a * sine)
            u, v = ds * (1 + a * bend_p), dt * (1 + b * bend_q)
            if depth > MAX_DEPTH or leaves > MAX_LEAVES or top + 4 > stack.shape[0]:
                raise ValueError("unresolved tube pair")
            if u + v > 1.1 * gap or k * (u + v) > 3 or ds * bend_p + dt * bend_q > 0.85:
                # Nearly equal sweeps split both panels, whichever is the test side.
                nx = 2 if u >= v * (1.0 - 1e-12) else 1
                ny = 2 if v >= u * (1.0 - 1e-12) else 1
                for i in range(nx - 1, -1, -1):
                    for j in range(ny - 1, -1, -1):
                        stack[top, 0], stack[top, 1] = s + i * ds / nx, ds / nx
                        stack[top, 2], stack[top, 3] = t + j * dt / ny, dt / ny
                        stack[top, 4] = depth + 1
                        top += 1
                continue
            leaves += 1
            for i in range(rule.shape[1]):
                r = s + ds * rule[0, i]
                test = at(p, r)
                for j in range(rule.shape[1]):
                    z = t + dt * rule[0, j]
                    source = at(q, z)
                    w = weights(rule[1, i] * rule[1, j] * ds * dt, r / p.length, z / q.length)
                    _angular(test, source, a, b, k, order, cache, g)
                    sample(state, test, source, w, g)

    @njit
    def integrate(state, p, q, a, b, k, order, rule, cache, g, stack):
        if bend(p) == 0 and bend(q) == 0 and norm2(cross(p.start.t, q.start.t)) < 1e-26:
            parallel(state, p, q, a, b, k, order, rule, cache, g)
        else:
            general(state, p, q, a, b, k, order, rule, cache, g, stack)

    return integrate


@njit
def _check(x, a, mt, y, b, ms, k, shift, rule):
    """Reject every dimension that the unchecked loops below rely on."""
    if (
        x.ndim != 2 or x.shape[0] < 1 or x.shape[1] != 16
        or y.ndim != 2 or y.shape[0] < 1 or y.shape[1] != 16
        or mt < 0 or mt > MAX_ORDER or ms < 0 or ms > MAX_ORDER
        or not (a > 0 and b > 0 and k >= 0)
        or shift.ndim != 1 or shift.shape[0] != 3
        or rule.ndim != 2 or rule.shape[0] != 2 or rule.shape[1] < 1
    ):  # fmt: skip
        raise ValueError("invalid tube pair arguments")


@njit
def _normal(row, i, e, f):
    # Multiplying a Fourier mode by a component of the unit normal needs one
    # higher harmonic, already present for hoop currents. lift supplies the
    # moments against -sin(phi) and cos(phi), in that order.
    _, minus_sine, cosine = lift(row, i, 0.0, 0.0)
    return e * cosine.real - f * minus_sine.real


@njit
def _add(v, row, col, n, m, i, j, moments, value):
    """Add one mode pair. Row n and column m hold the linear means."""
    area, dx, dy, dxy = moments
    v[row + i, col + j] += area * value
    if i == 0:
        v[row + n, col + j] += dx * value
    if j == 0:
        v[row + i, col + m] += dy * value
    if i == 0 and j == 0:
        v[row + n, col + m] += dxy * value


@njit
def _sheet_sample(state, x, y, w, g):
    out, row, col = state
    moments = (w[0][2][2], w[1], w[2], w[3])
    n, m = g.shape[1] - 2, g.shape[2] - 2  # real harmonics excluding the linear means
    for c in range(g.shape[0]):
        for j in range(m):
            for i in range(n):
                _add(out[c], row, col, n, m, i, j, moments, g[c, i, j].real)
                if g.shape[0] == 3:
                    # d = x - y, so the source normal enters with a minus.
                    radial = _normal(g[c, :, j], i, x.e[c], x.f[c])
                    _add(out[3], row, col, n, m, i, j, moments, radial)
                    radial = -_normal(g[c, i], j, y.e[c], y.f[c])
                    _add(out[4], row, col, n, m, i, j, moments, radial)


_integrate_sheets = _integrator(_sheet_sample)


@kernel
def sheets(x, a, mt, y, b, ms, shift, k, order, rule, out):
    """Add the real Green function moments between sheets on two disjoint paths.

    out is zeroed float64 of shape (1 or 5, panels*(2*mt+2), panels*(2*ms+2)).
    Five slices request the slopes for offset x, y, z and both radii.
    Raise ValueError for invalid arguments and for unresolved pairs.
    """
    _check(x, a, mt, y, b, ms, k, shift, rule)
    nt, ns = 2 * mt + 2, 2 * ms + 2
    if (
        (out.shape[0] != 1 and out.shape[0] != 5)
        or out.shape[1] != x.shape[0] * nt
        or out.shape[2] != y.shape[0] * ns
    ):
        raise ValueError("invalid tube pair arguments")
    offset = read(shift)
    cache = grids()
    g = np.empty((3 if out.shape[0] == 5 else 1, nt + 1, ns + 1), np.complex128)
    stack = np.empty((STACK_ROWS, 5))
    for i in range(x.shape[0]):
        p = shifted(unpack(x[i]), offset)
        for j in range(y.shape[0]):
            q = unpack(y[j])
            state = (out, i * nt, j * ns)
            _integrate_sheets(state, p, q, a, b, k, order, rule, cache, g, stack)


@njit
def _current_sample(state, x, y, w, g):
    block, au, av, bu, bv = state
    n, m = g.shape[1] - 2, g.shape[2] - 2  # real harmonics including the mean
    for c in range(g.shape[0]):
        accumulate(g[c], x, y, au, av, bu, bv, n, m, w, block[c])


_integrate_currents = _integrator(_current_sample)


@kernel
def mutual(target, source, k, shift, order, gauss, derivative, out):
    """Add the Galerkin reactions between two detached tubes.

    Each side is (mesh, unknowns, radius, m, rv, cv, vv, rd, cd, vd). out is
    zeroed complex128 with one leading slice, or with derivative one slice
    per translation direction of the target. Raise ValueError for invalid
    arguments and for unresolved pairs.
    """
    x, nt, a, mt, rv, cv, vv, rd, cd, vd = target
    y, ns, b, ms, rw, cw, vw, rc, cc, vc = source
    _check(x, a, mt, y, b, ms, k, shift, gauss)
    planes = 3 if derivative else 1
    if out.shape[0] != planes or out.shape[1] != nt or out.shape[2] != ns:
        raise ValueError("invalid tube pair arguments")
    test = projection(x.shape[0], nt, mt, rv, cv, vv, rd, cd, vd)
    trial = projection(y.shape[0], ns, ms, rw, cw, vw, rc, cc, vc)
    offset = read(shift)
    cache = grids()
    n, m = 2 * mt + 1, 2 * ms + 1
    # Vector block of both axial ends, the hoop and the bubble, then charge.
    block = np.empty((planes, (3 * n + 1) * (3 * m + 1) + (n + 1) * (m + 1)), np.complex128)
    g = np.empty((planes, n + 2, m + 2), np.complex128)
    stack = np.empty((STACK_ROWS, 5))
    for i in range(x.shape[0]):
        p = shifted(unpack(x[i]), offset)
        for j in range(y.shape[0]):
            q = unpack(y[j])
            block[:] = 0.0
            state = (block, a * p.u, a * p.v, b * q.u, b * q.v)
            _integrate_currents(state, p, q, a, b, k, order, gauss, cache, g, stack)
            for c in range(planes):
                project(test, i, trial, j, block[c], out[c])
