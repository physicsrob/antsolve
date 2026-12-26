"""Green function and translation slopes between disjoint circular rings.

The axial and azimuthal current factors are applied after this transform.
All resolution limits raise ValueError.
"""

from math import asinh, ceil, cos, hypot, inf, log, log1p, pi, sin, sqrt

import numpy as np
from numba import njit

from .geometry import add, cross, dot, mul, norm, sub
from .radial import radial

MAX_ORDER = 9
WIDTH = 2 * MAX_ORDER + 3  # allow one extra mode for the frame
MAX_RING_NODES = 384


@njit
def fourier(out, l, c, s):
    """Fill out[:l] with 1, cos(phi), sin(phi), cos(2 phi), sin(2 phi), ..."""
    if l < 1 or l > out.shape[0]:
        raise ValueError("invalid Fourier length")
    out[0] = 1
    if l > 1:
        out[1] = c
    if l > 2:
        out[2] = s
    for j in range(3, l):
        if j % 2:
            out[j] = c * out[j - 2] - s * out[j - 1]
        else:
            out[j] = c * out[j - 2] + s * out[j - 3]


@njit
def grids():
    """Empty table of periodic grids, for the duration of one top-level call."""
    return [np.empty((0, WIDTH))] * (MAX_RING_NODES + 1)


@njit
def ring_grid(cache, n):
    """Fourier modes at n periodic nodes, one row per node."""
    if n < 1 or n > MAX_RING_NODES or len(cache) <= n:
        raise ValueError("ring sampling limit")
    if cache[n].shape[0] != n:
        grid = np.empty((n, WIDTH))
        for i in range(n):
            u = 2 * pi * i / n
            fourier(grid[i], WIDTH, cos(u), sin(u))
        cache[n] = grid
    return cache[n]


# Far from a ring the phase still oscillates with k*a. The bound
# |J_l(ka)| <= (ka/2)^l / l! controls each aliased plane-wave mode.
@njit
def phase_cutoff(ka):
    if not (ka >= 0 and ka <= MAX_RING_NODES):
        raise ValueError("electrically large ring")
    tail = 1.0
    l = 0
    while tail > 1e-16:
        l += 1
        tail *= ka / (2 * l)
    return l


# Periodic nodes depend only on n. Round large n upward to limit the number
# of cached grids even on meshes with many different clearances.
@njit
def ring_count(alpha, a, m, k, order):
    if not alpha > 0:
        raise ValueError("unresolved ring separation")
    count = m + 2 + max((14.0 + order) / alpha + 2 * k * a, float(phase_cutoff(k * a)))
    if not count <= MAX_RING_NODES:
        raise ValueError("ring sampling limit")
    n = max(2 * m + 3, int(ceil(count)))
    return n if n <= 32 else ((n + 7) // 8) * 8


# With the source point fixed at cylindrical coordinates (rho,z) relative
# to the test ring, the nearest complex singularity has imaginary angle
# 2 asinh(sqrt((rho-a)^2+z^2)/(2 sqrt(a rho))). Bound this from below over
# the source ring, using a cylinder that contains it and an enclosing ball.
@njit
def ring_nodes(x, y, a, b, m, k, order):
    """Nodes on the ring of radius a at frame x, facing radius b at frame y."""
    if not (a >= 0 and b >= 0):
        raise ValueError("invalid ring radius")
    d = sub(x.p, y.p)
    z = dot(d, x.t)
    across = norm(sub(d, mul(x.t, z)))
    sine = norm(cross(x.t, y.t))
    off = max(abs(z) - b * sine, 0.0)
    rho = min(max(hypot(a, off), across - b), across + b)
    reach = hypot(rho - a, off)
    scale = 2 * sqrt(a * rho)
    if scale > 0:
        alpha = 2 * asinh(reach / scale)
        inner = norm(d) - b
        if inner > a:
            bound = log(inner / a)
            if bound > alpha:
                alpha = bound
        # A tube end facing the side of another can defeat both enclosures.
        # If the rule would exceed the node budget, project on the source
        # normal. For each source point its distance D to the test rim is
        # at least gap. Since rho <= a+D, alpha >= log(1+D/a).
        if alpha * (MAX_RING_NODES - m - 2 - 2 * k * a) < 14.0 + order:
            gap = abs(dot(d, y.t)) - a * sine
            if gap > 0.0:
                bound = log1p(gap / a)
                if bound > alpha:
                    alpha = bound
    elif reach > 0:
        alpha = inf  # zero radius, or the source on the axis: no singularity
    else:
        alpha = 0.0
    return ring_count(alpha, a, m, k, order)


@njit
def separated(cache, x, y, a, b, mt, ms, k, order, derivative, g):
    """Add the Fourier moments of G, or of grad G if derivative, to g.

    g[p, j, l] pairs mode j on the ring of radius a at frame x with mode l on
    the ring of radius b at frame y, for 2*mt+3 and 2*ms+3 modes. p is the
    Cartesian component of the gradient, or 0 for G itself.
    """
    lt = 2 * mt + 3
    ls = 2 * ms + 3
    parts = 3 if derivative else 1
    if (
        mt < 0
        or mt > MAX_ORDER
        or ms < 0
        or ms > MAX_ORDER
        or g.shape[0] < parts
        or g.shape[1] < lt
        or g.shape[2] < ls
    ):
        raise ValueError("invalid ring moment dimensions")
    nt = ring_nodes(x, y, a, b, mt, k, order)
    ns = ring_nodes(y, x, b, a, ms, k, order)
    t = ring_grid(cache, nt)
    s = ring_grid(cache, ns)
    scale = 1.0 / (4 * pi * nt * ns)
    dc = sub(x.p, y.p)
    source = np.empty((ns, 3))
    for j in range(ns):
        source[j, 0], source[j, 1], source[j, 2] = add(mul(y.e, b * s[j, 1]), mul(y.f, b * s[j, 2]))
    inner = np.empty((parts, WIDTH), dtype=np.complex128)
    for i in range(nt):
        px, py, pz = add(add(dc, mul(x.e, a * t[i, 1])), mul(x.f, a * t[i, 2]))
        inner[:, :ls] = 0
        for j in range(ns):
            dx = px - source[j, 0]
            dy = py - source[j, 1]
            dz = pz - source[j, 2]
            r2 = dx * dx + dy * dy + dz * dz
            if not r2 > 0:
                raise ValueError("coincident surface points")
            green, slope, _ = radial(k, scale, r2, False, derivative)
            if derivative:
                for l in range(ls):
                    f = s[j, l] * slope
                    inner[0, l] += dx * f
                    inner[1, l] += dy * f
                    inner[2, l] += dz * f
            else:
                for l in range(ls):
                    inner[0, l] += s[j, l] * green
        for p in range(parts):
            for j in range(lt):
                mode = t[i, j]
                for l in range(ls):
                    g[p, j, l] += mode * inner[p, l]


@njit
def lift(g, i, u, v):
    """For mode f_i return the inner products of the moments g against
    h f_i, -sin(phi) f_i and cos(phi) f_i, with h = 1 - u cos(phi) - v sin(phi).
    The latter two give the hoop vector.
    """
    if i < 0 or i + 2 + i % 2 >= g.shape[0]:
        raise ValueError("invalid ring mode")
    if i == 0:
        e = -g[2]
        f = g[1]
    else:
        n = (i + 1) // 2
        c0 = g[0] if n == 1 else g[2 * n - 3]
        s0 = 0j if n == 1 else g[2 * n - 2]
        c2 = g[2 * n + 1]
        s2 = g[2 * n + 2]
        if i % 2:
            e = 0.5 * (s0 - s2)
            f = 0.5 * (c0 + c2)
        else:
            e = 0.5 * (c2 - c0)
            f = 0.5 * (s0 + s2)
    t = g[i] - u * f + v * e
    return t, e, f
