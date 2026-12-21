"""Coulomb energy on two coaxial sheets by analytic Fourier projection."""

from functools import lru_cache
from math import fsum

import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.special import digamma, hyp2f1, roots_legendre


@lru_cache(None)
def _series(m):
    """Coefficients of P(x) - log(x) Q(x) for the zero-balanced 2F1."""
    j = np.arange(32)[:, None]
    n = np.arange(m + 1)
    q = np.cumprod((j[1:] - 0.5) * (j[1:] + n - 0.5) / j[1:] ** 2, axis=0)
    q = np.vstack((np.ones_like(n), q)) / np.pi
    p = q * (2 * digamma(j + 1) - digamma(j + 0.5) - digamma(j + n + 0.5))
    return np.stack((p, q, j * p - q, j * q), axis=1)


def _rings(z, r, s, m, dr, ds):
    """Mean cos(n theta)/R over the angle difference, or its derivative."""
    d = np.hypot(z, r - s)
    e = np.hypot(z, r + s)
    h = d + e
    q = 4 * r * s / h**2
    x = 4 * d * e / h**2  # 1-q^2, even when q rounds to one
    # Logarithmic derivatives keep both small q and small x resolved.
    ld = (r - s) * (dr - ds) / d**2
    le = (r + s) * (dr + ds) / e**2
    lh = (d * ld + e * le) / h
    lq = dr / r + ds / s - 2 * lh
    lx = ld + le - 2 * lh
    n = np.arange(m + 1)[:, None]
    f = np.empty((m + 1, len(z)))
    df = np.empty_like(f)
    far = x >= 0.125
    if far.any():
        y = q[far] ** 2
        c = np.cumprod(np.r_[1, 1 - 0.5 / np.arange(1, m + 1)])[:, None]
        f[:, far] = c * hyp2f1(0.5, n + 0.5, n + 1, y)
        df[:, far] = c * hyp2f1(1.5, n + 1.5, n + 2, y) * (y * lq[far] * (n + 0.5) / (n + 1))
    if (~far).any():
        t = x[~far]
        p, b, dp, db = polyval(t, _series(m))
        f[:, ~far] = p - np.log(t) * b
        df[:, ~far] = (dp - np.log(t) * db) * lx[~far]
    if dr or ds:
        f = df + f * (n * lq - lh)
    return (2 / h) * q**n * f


def _rule(width, distance, radius, rule):
    """Grade near the logarithm, then resolve each factor of two in z."""
    t, w = rule
    end = min(width, distance or radius / 8)
    if distance:
        zs, ws = [end * t], [end * w]
    else:
        zs, ws = [end * t**8], [end * 8 * t**7 * w]
    while end < width:
        step = min(end, width - end)
        zs.append(end + step * t)
        ws.append(step * w)
        end += step
    return np.concatenate(zs), np.concatenate(ws)


def _overlap(left, right, gap, radius, separation, rule):
    """Return z and the integrated weights of 1*1, 1*L, L*1 and L*L."""
    if gap is None:  # both signs of z on the same axial interval
        z, w = _rule(left, separation, radius, rule)
        u = z / left
        yield (
            z,
            2 * (left - z) * w * np.array([np.ones_like(z), 0 * z, 0 * z, (1 - u) ** 2 / 3 - u**2]),
        )
        return
    # Rising and falling overlaps of width t have opposite linear means.
    small, large = sorted((left, right))
    t, w = _rule(small, max(separation, gap), radius, rule)
    for sign, z in [(1, gap + t), (-1, gap + large + (small - t))]:
        a = sign * (t / left - 1)
        b = sign * (1 - t / right)
        yield z, w * t * np.array([np.ones_like(t), b, a, a * b + t**2 / (3 * left * right)])
    if small < large:
        # The shorter panel lies entirely inside the overlap. Its mean vanishes.
        t, w = _rule(large - small, max(separation, gap + small), radius, rule)
        v = (large - small - 2 * t) / large
        a, b = (0 * t, v) if left < right else (-v, 0 * t)
        yield (
            gap + small + t,
            w * small * np.array([np.ones_like(t), b, a, np.full_like(t, small / (3 * large))]),
        )


def gram(a, b, lengths, m, *, order=32, derivative=False):
    """Inner then outer, each panel ordered 1, cos, sin, ..., 1-2u.

    Return G in metres or dG/db at fixed inner radius and axial cuts.
    """
    if not 0 < a < b < np.inf or not all(0 < x < np.inf for x in lengths):
        raise ValueError("expected nested positive radii and positive panel lengths")
    if not 0 <= m <= 9:
        raise ValueError("logarithmic expansion tested for angular orders zero to nine")
    t, w = roots_legendre(order)
    rule = ((1 + t) / 2, w / 2)
    p = 2 * m + 2
    size = len(lengths) * p
    out = np.zeros((2 * size, 2 * size))
    for row, col, r, s in [(0, 0, a, a), (0, size, a, b), (size, size, b, b)]:
        if derivative and col == 0:
            continue
        dr, ds = int(derivative and row != 0), int(derivative)
        block = out[row : row + size, col : col + size]
        for i, left in enumerate(lengths):
            for j in range(i, len(lengths)):
                gap = None if i == j else fsum(lengths[i + 1 : j])
                pieces = _overlap(left, lengths[j], gap, r, abs(s - r), rule)
                moments = sum(_rings(z, r, s, m, dr, ds) @ w.T for z, w in pieces)
                moments /= 4 * np.pi
                pair = np.diag(np.r_[0, np.repeat(moments[1:, 0] / 2, 2), 0])
                pair[np.ix_([0, -1], [0, -1])] = moments[0].reshape(2, 2)
                u, v = slice(i * p, (i + 1) * p), slice(j * p, (j + 1) * p)
                block[u, v], block[v, u] = pair, pair.T
    out[size:, :size] = out[:size, size:].T
    return out
