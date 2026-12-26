"""Horizontal plane-wave spectrum of the electric current basis.

The reflected field, material coefficients and flux factors enter later.
Unresolvable phases raise ArithmeticError, invalid tables ValueError.
"""

import cmath
import math
from collections import namedtuple

import numpy as np
from numba import njit

from . import kernel
from .geometry import add, at, bend, mul, read, shifted, sub, unpack
from .projection import project_row, projection
from .rings import MAX_RING_NODES, WIDTH, grids, lift, ring_grid

# One mode: vertical cosine mu, horizontal sine u along the unit direction
# (dx, dy), and the phase rates in rad/m. The height factor is
# exp(-decay*z). A polarized pair is always (TE, TM).
Wave = namedtuple("Wave", "mu u dx dy horizontal vertical decay cutoff")


@njit
def _wave(w, k):
    return Wave(
        complex(w[0], w[1]), w[2], w[3], w[4], k * w[2], -k * w[0], -k * w[1],
        54 + math.log1p(2 * w[2]),
    )  # fmt: skip


@njit
def _abs2(z):
    return z.real * z.real + z.imag * z.imag


@njit
def _along(w, p):
    return w.dx * p[0] + w.dy * p[1]


@njit
def _polar(w, p):
    return w.dx * p[1] - w.dy * p[0], -w.mu * _along(w, p) - w.u * p[2]


@njit
def _argument(w, p):
    return complex(-w.decay * p[2], w.horizontal * _along(w, p) + w.vertical * p[2])


@njit
def _phase(w, p, drop):
    # A scaled periodic ring rule factors out the attenuation at the
    # lowest point. Horizontal and propagating phases are unchanged.
    z = complex(-w.decay * (p[2] - drop), w.horizontal * _along(w, p) + w.vertical * p[2])
    if z.real > 0:
        raise ArithmeticError("growing wave at a source")
    return cmath.exp(z)


@njit
def _negligible(w, low):
    # The TM basis has norm <= 1+2u. A discarded panel therefore contributes
    # at most exp(-54) times the integral of the absolute trial current.
    return w.decay * low > w.cutoff


@njit
def _line(w, start, step, drop):
    """Exact integrals on 0<=t<=1 of exp(a+zt) against the left and right
    hats, the constant and the mean quadratic correction 4t(1-t)."""
    z = _argument(w, step)
    if _abs2(z) < 4:
        # A(x)=sinh(x)/x and C(x)=A'(x)/x at x=z/2. Both are even
        # entire functions and C(0)=1/3. Avoid endpoint cancellation.
        x = 0.5 * z
        x2 = x * x
        term = a = 1 + 0j
        c = 1 / 3 + 0j
        for n in range(1, 12):
            term *= x2 / (2 * n * (2 * n + 1))
            a += term
            c += term / (2 * n + 3)
            if _abs2(term) < 1e-34:
                break
        mid = _phase(w, add(start, mul(step, 0.5)), drop)
        mean = mid * a
        left = 0.5 * mid * (a - x * c)
        right = 0.5 * mid * (a + x * c)
        bubble = 2 * mid * c
    else:
        # Use actual endpoint heights even when Re(z) is very large.
        first = _phase(w, start, drop)
        last = _phase(w, add(start, step), drop)
        mean = (last - first) / z
        left = (mean - first) / z
        right = (last - mean) / z
        bubble = 4 * (right - left) / z
    return left, right, mean, bubble


@njit
def _barycentric(w, vertices, shift, moment):
    """Barycentric moments on the unit simplex. Differentiate the second
    divided difference of exp at the three vertex exponents. The outer
    denominator uses the largest exponent gap. Inner gaps may vanish."""
    first = 0
    longest = -1.0
    for i in range(3):
        length = _abs2(_argument(w, sub(vertices[(i + 2) % 3], vertices[i])))
        if length > longest:
            longest = length
            first = i
    i, j, l = first, (first + 1) % 3, (first + 2) % 3
    x, y, z = vertices[i], vertices[j], vertices[l]
    gap = _argument(w, sub(z, x))
    if longest >= 1:
        xy_left, xy_right, xy_mean, _ = _line(w, add(x, shift), sub(y, x), 0.0)
        yz_left, yz_right, yz_mean, _ = _line(w, add(y, shift), sub(z, y), 0.0)
        integral = (yz_mean - xy_mean) / gap
        moment[i] = (integral - xy_left) / gap
        moment[j] = (yz_left - xy_right) / gap
        moment[l] = (yz_right - integral) / gap
    else:
        # For a=y-x and b=z-x in exponent space the moments, divided
        # by exp(x), sum (1,r+1,s+1)*a^r*b^s/(r+s+3)! over r,s >= 0.
        # Accumulate by total degree, with a bound independent of signs.
        a = _argument(w, sub(y, x))
        h = f = g = power = 1 + 0j
        u = v = t = 1 / 6 + 0j
        inv = limit = 1 / 6
        radius = math.sqrt(longest)
        for n in range(1, 19):
            power *= gap
            h = a * h + power
            f = h + a * f
            g = h + gap * g
            inv /= n + 3
            u += inv * h
            v += inv * f
            t += inv * g
            limit *= radius / (n + 3)
            if limit * (n + 1) * (n + 1) < 1e-18:
                break
        phase = _phase(w, add(x, shift), 0.0)
        moment[i] = phase * u
        moment[j] = phase * v
        moment[l] = phase * t


@njit
def _triangle(w, vertices, labels, shift, n, moment, out):
    _barycentric(w, vertices, shift, moment)
    for i in range(3):
        index = labels[i]
        if index == 0:
            continue
        if index < -n or index > n:
            raise ValueError("invalid edge index")
        j, l = (i + 1) % 3, (i + 2) % 3
        # Unit-flux shape (r-vertex_i)/(2A) cancels the area Jacobian.
        js, jp = _polar(w, sub(vertices[j], vertices[i]))
        ls, lp = _polar(w, sub(vertices[l], vertices[i]))
        col = abs(index) - 1
        sign = -1.0 if index < 0 else 1.0
        out[0, col] += sign * (js * moment[j] + ls * moment[l])
        out[1, col] += sign * (jp * moment[j] + lp * moment[l])


@njit
def _analytic_ring(p, q, m, g):
    """Angular Fourier moments of exp(p cos(phi)+q sin(phi)). Powers of the
    two complex directions are kept separate. No complex angle, square root
    or division by the transverse wave number is required."""
    product = 0.25 * (p * p + q * q)
    cosine = 1 + 0j
    sine = 0j
    for l in range(m + 2):
        factor = term = 1 + 0j
        for j in range(1, 17):
            term *= product / (j * (j + l))
            factor += term
            if _abs2(term) < 1e-34:
                break
        if l == 0:
            g[0] = factor
        else:
            g[2 * l - 1] = factor * cosine
            g[2 * l] = factor * sine
        scale = 1 / (2 * l + 2)
        cosine, sine = (p * cosine - q * sine) * scale, (p * sine + q * cosine) * scale


@njit
def _periodic_count(rho, m, u):
    """For a degree d Taylor polynomial of the ring exponential, a periodic
    rule with N>d+m+1 nodes integrates every needed Fourier coefficient.
    Including center attenuation bounds the Taylor remainder by rho^n/n!
    for n=d+1. The metric and hoop direction need one extra harmonic."""
    if not rho < MAX_RING_NODES:
        raise ArithmeticError("large ring phase")
    tail = 1.0
    tolerance = 1e-16 / (1 + 2 * u)
    for n in range(1, MAX_RING_NODES - m):
        tail *= rho / n
        if tail <= tolerance:
            return ((n + m + 1 + 31) // 32) * 32
    raise ArithmeticError("ring phase exceeds sampling limit")


@njit
def _ring(w, x, panel, a, m, rho, cache, g, ring):
    """Fill ring[polarization, 0 axial or 1 hoop, harmonic] for the section
    at frame x and return the height removed from the attenuation."""
    p = _argument(w, x.e) * a
    q = _argument(w, x.f) * a
    drop = 0.0
    if rho <= 1.5:
        _analytic_ring(p, q, m, g)
    else:
        # For a large argument direct integration avoids cancellation
        # in the series. Combine the physical height with the largest
        # radial exponential before taking either exponential.
        count = _periodic_count(rho, m, w.u)
        table = ring_grid(cache, count)
        if w.decay > 0:
            drop = a * math.hypot(x.e[2], x.f[2])
        terms = 2 * m + 3
        g[:terms] = 0
        for i in range(count):
            z = p * table[i, 1] + q * table[i, 2]
            sample = cmath.exp(complex(z.real - w.decay * drop, z.imag)) / count
            for j in range(terms):
                g[j] += table[i, j] * sample
    ts, tp = _polar(w, x.t)
    es, ep = _polar(w, x.e)
    fs, fp = _polar(w, x.f)
    for j in range(2 * m + 1):
        h, minus_sin, cos = lift(g, j, a * panel.u, a * panel.v)
        ring[0, 0, j] = ts * h
        ring[1, 0, j] = tp * h
        ring[0, 1, j] = es * minus_sin + fs * cos
        ring[1, 1, j] = ep * minus_sin + fp * cos
    return drop


@njit
def _add(local, ring, p, left, right, mean, bubble):
    """Add one ring to the panel shapes: both hats, the hoop mean and the
    mean axial bubble in the last column."""
    for c in range(2):
        for j in range(p):
            local[c, j] += ring[c, 0, j] * left
            local[c, p + j] += ring[c, 0, j] * right
            local[c, 2 * p + j] += ring[c, 1, j] * mean
        local[c, 3 * p] += ring[c, 0, 0] * bubble


@njit
def _tube(w, mesh, offset, height, a, k, gauss, lifts, m, buffers, cache, out):
    g, straight, curved, local, scalar = buffers
    p = 2 * m + 1
    rate = k * max(1.0, w.u)
    rho = rate * a
    cached = -1.0
    straight_drop = 0.0
    for i in range(mesh.shape[0]):
        if _negligible(w, height[i]):
            continue
        panel = shifted(unpack(mesh[i]), offset)
        length = panel.length
        local[:, : 3 * p + 1] = 0
        if panel.u == 0 and panel.v == 0:
            if cached != panel.section:
                straight_drop = _ring(w, panel.start, panel, a, m, rho, cache, g, straight)
                cached = panel.section
            left, right, mean, bubble = _line(
                w, panel.start.p, mul(panel.start.t, length), straight_drop
            )
            _add(local, straight, p, length * left, length * right, length * mean, length * bubble)
        else:
            # Bound both the rotation and phase excursion across each
            # Gauss interval, including the longer outside edge of the bend.
            turn = length * bend(panel)
            steps = max(turn / 0.6, rate * (length + a * turn) / 2)
            if not steps <= 1024:
                raise ArithmeticError("arc phase exceeds sampling limit")
            pieces = max(1, math.ceil(steps))
            for part in range(pieces):
                for l in range(gauss.shape[1]):
                    t = (part + gauss[0, l]) / pieces
                    x = at(panel, t * length)
                    drop = _ring(w, x, panel, a, m, rho, cache, g, curved)
                    factor = _phase(w, x.p, drop) * (length * gauss[1, l] / pieces)
                    _add(local, curved, p, factor * (1 - t), factor * t, factor,
                         factor * (4 * t * (1 - t)))  # fmt: skip
        project_row(lifts, i, local[0], scalar, out[0])
        project_row(lifts, i, local[1], scalar, out[1])


@njit
def _conjugate_pair(waves, i, out):
    """For real electric basis functions at opposite evanescent azimuths,
    changing d to -d conjugates the phase. TE also reverses and the TM
    polarization is conjugated. Check the actual pair, so isolated rays and
    arbitrary orderings retain the direct evaluation."""
    if i % 2 == 0:
        return False
    w, v = waves[i], waves[i - 1]
    if not (
        w[0] == 0 and v[0] == 0 and w[1] == v[1] and w[2] == v[2]
        and w[3] == -v[3] and w[4] == -v[4]
    ):  # fmt: skip
        return False
    for j in range(out.shape[2]):
        out[i, 0, j] = -out[i - 1, 0, j].conjugate()
        out[i, 1, j] = out[i - 1, 1, j].conjugate()
    return True


@njit
def _output(n, shift, waves):
    if n < 1 or shift.shape[0] < 3 or waves.shape[0] < 1 or waves.shape[1] != 5:
        raise ValueError("invalid mode dimensions")
    return np.zeros((waves.shape[0], 2, n), dtype=np.complex128)


@kernel
def tube_modes(mesh, height, radius, m, row, col, value, gauss, n, k, shift, waves):
    """Transforms (modes, 2, n) of a tube from its packed panel rows, the
    lowest shifted height of each panel, its sparse vector lift and a Gauss
    rule with rows (nodes, weights) on the unit interval."""
    out = _output(n, shift, waves)
    panels = mesh.shape[0]
    if (
        panels < 1 or mesh.shape[1] != 16 or height.shape[0] != panels
        or m < 0 or 2 * m + 3 > WIDTH or gauss.shape[0] != 2 or gauss.shape[1] < 1
    ):  # fmt: skip
        raise ValueError("invalid panel dimensions")
    # Only currents radiate here, so the charge lift stays empty.
    lifts = projection(panels, n, m, row, col, value, row[:0], col[:0], value[:0])
    buffers = (
        np.zeros(WIDTH, dtype=np.complex128),
        np.zeros((2, 2, WIDTH), dtype=np.complex128),
        np.zeros((2, 2, WIDTH), dtype=np.complex128),
        np.zeros((2, 3 * WIDTH + 1), dtype=np.complex128),
        np.zeros(2 * m + 2, dtype=np.complex128),
    )
    cache = grids()
    offset = read(shift)
    for i in range(waves.shape[0]):
        if not _conjugate_pair(waves, i, out):
            _tube(_wave(waves[i], k), mesh, offset, height, radius, k, gauss, lifts, m,
                  buffers, cache, out[i])  # fmt: skip
    return out


@kernel
def sheet_modes(xyz, labels, n, k, shift, waves):
    """Transforms (modes, 2, n) of the triangles xyz[face, vertex, axis]
    with signed one-based edge labels. Zero marks an open edge."""
    out = _output(n, shift, waves)
    faces = xyz.shape[0]
    if xyz.shape[1] != 3 or xyz.shape[2] != 3 or labels.shape[0] != faces or labels.shape[1] != 3:
        raise ValueError("invalid triangle dimensions")
    offset = read(shift)
    moment = np.zeros(3, dtype=np.complex128)
    for i in range(waves.shape[0]):
        if _conjugate_pair(waves, i, out):
            continue
        w = _wave(waves[i], k)
        for j in range(faces):
            x = xyz[j]
            if _negligible(w, min(x[0, 2], x[1, 2], x[2, 2]) + offset[2]):
                continue
            vertices = (read(x[0]), read(x[1]), read(x[2]))
            _triangle(w, vertices, labels[j], offset, n, moment, out[i])
    return out
