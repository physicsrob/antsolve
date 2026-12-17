"""Green integral over one wire piece, all lengths in wavelengths."""

from functools import lru_cache
from math import pi

import numpy as np

K = 2 * pi


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


SIX = tuple(tuple(map(float, x)) for x in rule(6))


def fixed(xp, z, rho, h, n):
    """Integrate the oscillatory remainder. Extract 1/R analytically everywhere.
    Split at the closest point on the segment to avoid a cusp on self terms.
    A loop over nodes keeps peak inference storage independent of quadrature order.
    """
    left = -h - z
    right = h - z
    integral = xp.asinh(right / rho) - xp.asinh(left / rho)
    mid = xp.minimum(xp.maximum(left, 0 * left), right)
    # Self terms are centered. Split only for interior closest points.
    for lo, hi in [(left, mid), (mid, right)]:
        width = (hi - lo) * 0.5
        for t, w in zip(*(SIX if n == 6 else rule(n))):
            x = lo + float(1 + t) * width
            r = xp.sqrt(x * x + rho * rho)
            integral = integral + float(w) * width * xp.expm1(-1j * K * r) / r
    return integral


def legacy(xp, z, rho, h, diag):
    """Variable step Romberg quadrature at NEC's 1e-4 local threshold.

    Research reference for branch parity. Vectorize across the outstanding
    interactions. This has data-dependent control flow and is not a GPU target.
    """
    shape = z.shape

    def scalar(a):
        return xp.broadcast_to(a, shape).reshape(-1)

    d = scalar(diag)
    r = scalar(rho) * K
    zz = scalar(z) * K
    half = scalar(h) * K
    start = -half
    span = xp.where(d, half, 2 * half)
    end = start + span
    pos = start
    step = span
    score = 0 * pos
    total = 0j * pos

    def sample(x):
        radius = xp.sqrt(r * r + (x - zz) ** 2)
        regular = xp.cos(radius) / radius
        re = xp.where(
            d,
            xp.where(
                radius < 0.2,
                radius * (-0.5 + radius**2 * (1 / 24 - radius**2 / 720)),
                regular - 1 / radius,
            ),
            regular,
        )
        return re - 1j * xp.sin(radius) / radius

    def good(a, b):
        limit = 1e-4 * xp.maximum(abs(b.real), abs(b.imag))
        return xp.maximum(abs((a - b).real), abs((a - b).imag)) <= limit

    active = span > 0
    for _ in range(256):
        if not bool(active.any()):
            break
        width = xp.minimum(end - pos, step)
        s = sample(pos) + sample(pos + width)
        m = sample(pos + width / 2)
        t = (s + 2 * m) / 4
        u = (s + 4 * m) / 6
        early = good(t, u)
        q = sample(pos + width / 4) + sample(pos + 3 * width / 4)
        v = (s + 2 * m + 4 * q) / 12
        w = (16 * v - u) / 15
        accept = active & (early | good(v, w) | (step <= span / 65536))
        total = total + xp.where(accept, width * xp.where(early, u, w), 0j * total)
        pos = xp.where(accept, pos + width, pos)
        score = xp.where(accept, score + 1 + early, score * 0)
        grow = (score >= 4) & (step < span)
        step = xp.where(accept, xp.where(grow, step * 2, step), step / 2)
        score = xp.where(grow, score * 0 + 1, score)
        active = (end - pos) > span / (10 * 65536)
    else:
        raise ArithmeticError("Difficult interaction exceeded research work bound")
    return xp.where(d, 2 * (total + xp.asinh(half / r)), total).reshape(shape)


def moment(xp, z, rho, h, n):
    # Extract the first two nonsmooth odd radial powers, in addition to 1/R.
    left = -h - z
    right = h - z

    def primitive(x):
        r = xp.sqrt(x * x + rho * rho)
        inv = xp.asinh(x / rho)
        r1 = (x * r + rho * rho * inv) / 2
        r3 = (x * r**3 + 3 * rho * rho * r1) / 4
        return inv - K * K * r1 / 2 + K**4 * r3 / 24

    result = primitive(right) - primitive(left)
    for t, w in zip(*(SIX if n == 6 else rule(n))):
        x = float(t) * h - z
        r = xp.sqrt(x * x + rho * rho)
        result = result + float(w) * h * (
            xp.expm1(-1j * K * r) / r + K * K * r / 2 - K**4 * r**3 / 24
        )
    return result
