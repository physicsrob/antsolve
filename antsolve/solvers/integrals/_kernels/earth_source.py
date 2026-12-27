"""Projected Sommerfeld table integral on one source, with its seeded adjoint.

Mirrors ``table._panels`` and ``table.integrate`` for a single shifted ray.
The source is cut where the ray ``d - t*v`` crosses a table stencil sphere or
cone, each piece is halved until it is short against its distance from the
image origin and axis, and every leaf uses the fixed Gauss rule. Subdivision
decisions carry no derivative. Cut positions, ends, nodes and weights do.
"""

from math import copysign, cos, sin, sqrt

import numpy as np
from numba import njit

from .earth_point import near_point

_DEPTH = 60  # the dyadic index stays in int64, far below any useful panel
_BAND = 64 * 2.220446049250313e-16  # relative discriminant band of a tangency


@njit(nogil=True)
def _push(cuts, n, a, b, c, T, code):
    """windows.roots for a*t**2 + 2*b*t + c. Keep interior roots sorted.

    Each row holds the root, dF/dt = 2*(a*t + b) there, the surface code
    and a slot for the adjoint. A tangent or a padded root adds nothing.
    ``_grazing`` reports a discriminant whose sign rounding can decide.
    """
    disc = b * b - a * c
    if not disc > 0.0:
        return n
    root = copysign(sqrt(disc), b)
    q = -b - root
    for which in range(2):
        if which == 0:
            num, den, slope = q, a, -2.0 * root
        else:
            num, den, slope = c, q, 2.0 * root
        if not abs(num) < abs(den) * T:
            continue
        t = num / den
        j = n
        while j > 0 and cuts[j - 1, 0] > t:
            cuts[j, 0] = cuts[j - 1, 0]
            cuts[j, 1] = cuts[j - 1, 1]
            cuts[j, 2] = cuts[j - 1, 2]
            j -= 1
        cuts[j, 0] = t
        cuts[j, 1] = slope
        cuts[j, 2] = code
        n += 1
    return n


@njit(nogil=True)
def _grazing(a, b, c, T, scale):
    """Whether rounding can decide if a*t**2 + 2*b*t + c cuts the source.

    ``scale`` bounds the terms of b*b - a*c before any subtraction. Inside
    the band a root lies within sqrt(bound)/|a| of the extremum -b/a, so a
    tangency that stays outside (-T, T) is left alone.
    """
    bound = _BAND * scale
    return abs(b * b - a * c) <= bound and abs(b) - sqrt(bound) < abs(a) * T


@njit(nogil=True)
def _stencils(cuts, d, v, T, radial2, tangent2):
    """table._stencils(d, -v, T): sphere code -1, cone code tan(theta)**2.

    Returns the cut count and whether any surface is ``_grazing``.
    """
    n = 0
    near = False
    a = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
    b = -(d[0] * v[0] + d[1] * v[1] + d[2] * v[2])
    c = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
    for i in range(radial2.shape[0]):
        r2 = radial2[i]
        n = _push(cuts, n, a, b, c - r2, T, -1.0)
        near = near or _grazing(a, b, c - r2, T, b * b + a * (c + r2))
    ah, az = v[0] * v[0] + v[1] * v[1], v[2] * v[2]
    bh, bz = -(d[0] * v[0] + d[1] * v[1]), -(d[2] * v[2])
    ch, cz = d[0] * d[0] + d[1] * d[1], d[2] * d[2]
    for i in range(tangent2.shape[0]):
        th = tangent2[i]
        aa, bb, cc = az - th * ah, bz - th * bh, cz - th * ch
        n = _push(cuts, n, aa, bb, cc, T, th)
        size = abs(bz) + th * abs(bh)
        near = near or _grazing(aa, bb, cc, T, size * size + (az + th * ah) * (cz + th * ch))
    return n, near


@njit(nogil=True)
def scratch(par):
    """Cut rows for ``integrate``. Every stencil surface adds at most two."""
    return np.empty((2 * (par[5].shape[0] + par[6].shape[0]), 4))


@njit(nogil=True)
def integrate(d, v, axes, p, T, par, grad, seed, cuts):
    """Integrate p·E over t in [-T, T] against 1, sin(k*t) and cos(k*t).

    d is the shifted ray origin, v the reflected source direction with its
    ``source_axes`` and p the effective testing direction. ``cuts`` is
    caller-owned ``scratch(par)`` memory, overwritten here. Returns
    (y0, y1, y2) followed by the real adjoints of d, v, p and T for
    Re(sum(conj(seed)*dy)), zero without grad, and last whether a stencil
    surface is tangent to the source within rounding. Such a result is
    valid for one side of the tangency, which need not be the PyTorch side.
    """
    k = par[0]
    radial2, tangent2, nodes, weights = par[5], par[6], par[7], par[8]
    order = nodes.shape[0]
    d0, d1, d2 = d
    v0, v1, v2 = v
    y0 = 0j
    y1 = 0j
    y2 = 0j
    gdx = gdy = gdz = 0.0
    gvx = gvy = gvz = 0.0
    gpx = gpy = gpz = 0.0
    gT = 0.0
    c0, c1, c2 = seed[0].conjugate(), seed[1].conjugate(), seed[2].conjugate()

    n, near = _stencils(cuts, d, v, T, radial2, tangent2)
    if grad:
        for j in range(n):
            cuts[j, 3] = 0.0
    speed = v0 * v0 + v1 * v1

    for j in range(n + 1):
        lo = -T if j == 0 else cuts[j - 1, 0]
        hi = T if j == n else cuts[j, 0]
        if not hi > lo:
            continue
        M, H = (lo + hi) / 2, (hi - lo) / 2
        gM = 0.0
        gH = 0.0
        # Depth-first walk of the dyadic tree without a stack. A leaf at
        # level L with index i spans M + (2*i - 2**L + (0..2)) * H / 2**L.
        L = 0
        i = 0
        scale = 1.0
        while True:
            h = H * scale
            off = float(2 * i + 1 - (1 << L))
            m = M + off * h
            x, y, z = d0 - m * v0, d1 - m * v1, d2 - m * v2
            rho2 = x * x + y * y
            width = h * h
            if width > 0.25 * (rho2 + z * z) or width * speed > 0.25 * (rho2 + 1e-24):
                if m + 0.5 * h == m or L >= _DEPTH:
                    raise ArithmeticError("Sommerfeld panel below floating-point resolution")
                L += 1
                i *= 2
                scale *= 0.5
                continue

            gm = 0.0
            gh = 0.0
            for q in range(order):
                node = nodes[q]
                w = weights[q]
                t = m + h * node
                kt = k * t
                sn = sin(kt)
                cs = cos(kt)
                F = near_point((d0 - t * v0, d1 - t * v1, d2 - t * v2), v, axes, p, par, grad)
                f = F[0]
                hw = h * w
                y0 += hw * f
                y1 += (hw * sn) * f
                y2 += (hw * cs) * f
                if grad:
                    c = c0 + c1 * sn + c2 * cs
                    cw = hw * c
                    ax = (cw * F[1]).real
                    ay = (cw * F[2]).real
                    az = (cw * F[3]).real
                    gdx += ax
                    gdy += ay
                    gdz += az
                    gvx += (cw * F[4]).real - t * ax
                    gvy += (cw * F[5]).real - t * ay
                    gvz += (cw * F[6]).real - t * az
                    gpx += (cw * F[7]).real
                    gpy += (cw * F[8]).real
                    gpz += (cw * F[9]).real
                    gt = hw * k * ((c1 * cs - c2 * sn) * f).real - (ax * v0 + ay * v1 + az * v2)
                    gm += gt
                    gh += node * gt + w * (c * f).real
            gM += gm
            gH += (off * gm + gh) * scale

            while L > 0 and i & 1:
                i >>= 1
                L -= 1
                scale *= 2.0
            if L == 0:
                break
            i += 1

        if grad:
            glo, ghi = 0.5 * (gM - gH), 0.5 * (gM + gH)
            if j == 0:
                gT -= glo
            else:
                cuts[j - 1, 3] += glo
            if j == n:
                gT += ghi
            else:
                cuts[j, 3] += ghi

    if grad:
        # Simple crossing of F(d - t*v) = 0: dt = -dF·(dd - t*dv) / (dF/dt).
        for j in range(n):
            g = cuts[j, 3]
            if g == 0.0:
                continue
            t = cuts[j, 0]
            lam = -g / cuts[j, 1]
            code = cuts[j, 2]
            x, y, z = d0 - t * v0, d1 - t * v1, d2 - t * v2
            if code < 0.0:
                fx, fy, fz = 2.0 * x, 2.0 * y, 2.0 * z
            else:
                fx, fy, fz = -2.0 * code * x, -2.0 * code * y, 2.0 * z
            gdx += lam * fx
            gdy += lam * fy
            gdz += lam * fz
            gvx -= t * lam * fx
            gvy -= t * lam * fy
            gvz -= t * lam * fz

    return (y0, y1, y2, gdx, gdy, gdz, gvx, gvy, gvz, gpx, gpy, gpz, gT, near)
