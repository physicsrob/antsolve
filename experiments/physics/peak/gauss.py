"""Separable outgoing kernel on points and Legendre intervals, SI units."""

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre


def contour(k, pitch, order=10, bend=1.0):
    """Gaussians for exp(-jkr)/(4 pi r). Quarter-circle turn, then a real ray."""

    def panel(a, b, n):
        x, w = roots_legendre(n)
        return a + (b - a) * (1 + x) * 0.5, w * (b - a) * 0.5

    # Equalise peak growth on the imaginary and positive real arcs.
    radius = bend * np.sqrt(k / (2 * np.sqrt(3.0)))
    t, w = panel(0, radius, 2 * order)
    points = [(1j * t, 1j * w)]
    theta, w = panel(np.pi / 2, 0, 3 * order)
    t = radius * np.exp(1j * theta)
    points.append((t, 1j * w * t))
    while radius < 8 / pitch:
        t, w = panel(0, np.log(2.0), order)
        q = radius * np.exp(t)
        points.append((q, w * q))
        radius *= 2
    u, w = panel(0, 1 / radius, order)
    points.append((1 / u, w / u**2))
    t, w = (np.concatenate(a) for a in zip(*points))
    return t, w * np.exp((k / (2 * t)) ** 2) / (2 * np.pi**1.5)


def _overlap(x, u, p, q, sign, r):
    """Integral over x in the common interval at fixed r=x-sign*u."""
    a, b = x[:-1, None, None], x[1:, None, None]
    c, d = u[None, :-1, None], u[None, 1:, None]
    c0, d0 = (c, d) if sign > 0 else (-d, -c)
    left, right = np.maximum(a, r + c0), np.minimum(b, r + d0)
    t, w = roots_legendre((p + q) // 2 + 1)
    center = (left + right) / 2
    half = np.maximum(right - left, 0) / 2
    pos = center[..., None] + half[..., None] * t
    y = sign * (pos - r[..., None])
    basis = legvander((2 * pos - (a + b)[..., None]) / (b - a)[..., None], p)
    src = legvander((2 * y - (c + d)[..., None]) / (d - c)[..., None], q)
    return half[..., None, None] * ((basis.swapaxes(-1, -2) * w) @ src)


def _moments(t, left, right, degree, count):
    """Integrate one polynomial segment of an overlap for all Gaussian widths."""
    q, w = roots_legendre(count)
    nodes = t[:, None, None, None]
    bound = np.where(nodes.imag == 0, 7.8 / abs(nodes), np.inf)
    lo, hi = (np.clip(x[None, :, :, None], -bound, bound) for x in (left, right))
    h = (hi - lo) / 2
    r = lo + h * (q + 1)
    span = right - left
    unit = (2 * (r - left[None, :, :, None]) / np.where(span, span, 1.0)[None, :, :, None]) - 1
    unit = np.where(h > 0, unit, 0)
    g = w * h * np.exp(-((nodes * r) ** 2))
    v = legvander(unit, degree)
    return np.einsum("...i,...ij->...j", g, v), np.einsum(
        "...i,...ij->...j", (-2 * nodes**2 * r) * g, v
    )


def integrate(t, x, u, p, q, sign, count):
    """Unnormalized interval pairs and their test gradients.

    At fixed displacement r, the overlap of polynomial degrees p, q is
    polynomial in r through degree p+q+1 between overlap knots. Project
    those polynomials once. Integrate over r with independent Gauss rules.
    """
    a, b = x[:-1, None], x[1:, None]
    c, d = (u[None, :-1], u[None, 1:]) if sign > 0 else (-u[None, 1:], -u[None, :-1])
    knots = (a - d, np.minimum(a - c, b - d), np.maximum(a - c, b - d), b - c)
    m = p + q + 1
    s, w = roots_legendre(m + 1)
    project = legvander(s, m).T * w
    project *= np.arange(0.5, m + 1)[:, None]
    result = np.zeros((2, len(t), len(a), len(c[0]), p + 1, q + 1), complex)
    for lo, hi in zip(knots, knots[1:]):
        r = lo[..., None] + (hi - lo)[..., None] * (s + 1) / 2
        v = _overlap(x, u, p, q, sign, r)
        coeff = project @ v.reshape(*lo.shape, m + 1, -1)
        moments = np.array(_moments(t, lo, hi, m, count))
        result += np.einsum("...ijn,ijnab->...ijab", moments, coeff.reshape(v.shape))
    return result.swapaxes(3, 4).reshape(2, len(t), len(a) * (p + 1), -1)


def sample(t, x, p, points, count):
    """Intervals against point sources, then the two faces at x[0],x[-1]."""
    a, b = x[:-1, None], x[1:, None]
    v, d = _moments(t, a - points, b - points, p, count)
    r = x[[0, -1], None] - points
    fixed = np.exp(-((t[:, None, None] * r) ** 2))
    deriv = -2 * t[:, None, None] ** 2 * r * fixed
    seg = np.array([v, d]).swapaxes(3, 4).reshape(2, len(t), -1, len(points))
    return np.concatenate([seg, np.array([fixed, deriv])], axis=2)


def axis(t, x, p, sign, count):
    """Receiver and source interval moments with two isolated end planes."""
    v = integrate(t, x, x, p, p, sign, count)
    edge = sample(t, x, p, sign * x[[0, -1]], count)
    rows = edge[:, :, :-2, :].swapaxes(-1, -2).copy()
    rows[1] *= -sign
    return np.concatenate([np.concatenate([v, rows], axis=2), edge], axis=3)
