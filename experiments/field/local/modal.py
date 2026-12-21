"""Modal primitives for a straight circular current sheet.

The cylinder radius is a. The observer has radius a+h. All angles
are relative to the observer. Angular averages run from 0 to pi by
reflection. The azimuthal Fourier functions here are unnormalized.
"""

from functools import lru_cache
from math import pi

import numpy as np


@lru_cache(maxsize=8)
def gauss(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return (1 + t) / 2, w / 2


def _primitives(x, a, h, k, modes, order, terms):
    """Antiderivatives in x of x**p exp(-jkR)/R for p=0,1,2.

    The integration constant depends on the source angle only. For a
    straight sheet the caller needs their differences at the two ends.
    """
    t, w = gauss(order)
    # A power map resolves the integrable log(sin(theta/2)) endpoint.
    phi = pi * t**6
    cosine = (6 * t**5 * w)[:, None] * np.cos(phi[:, None] * np.arange(modes))
    b2 = h**2 + 4 * a * (a + h) * np.sin(phi / 2) ** 2
    x = x[:, None]
    r = np.sqrt(x**2 + b2)
    if k * r.max() > 3 or r.max() > 30 or k > 50:
        raise ValueError("the short Taylor series is for this feeder experiment only")
    # S_n = integral of R**(n-1) dx. Recur separately for even and odd n.
    s = [np.arcsinh(x / np.sqrt(b2)), x]
    p0 = np.zeros_like(r, dtype=complex)
    p1, p2 = p0.copy(), p0.copy()
    c, power = 1.0, r
    for n in range(terms):
        base = s[n % 2]
        higher = (x * power + (n + 1) * b2 * base) / (n + 2)
        s[n % 2] = higher
        p0 += c * base
        p1 += c / (n + 1) * power
        p2 += c * (higher - b2 * base)
        c *= -1j * k / (n + 1)
        power = power * r
    return np.stack((p0 @ cosine, p1 @ cosine, p2 @ cosine), axis=-1)


def _constant(a, k, modes, order):
    """Finite part after removing log(8a/|x|)/(pi a) at x=h=0."""
    t, w = gauss(order)
    phi = pi * t
    d = 2 * a * np.sin(phi / 2)
    smooth = np.expm1(-1j * k * d) / d
    harmonic = np.cumsum(np.r_[0.0, 1 / (2 * np.arange(1, modes) - 1)])
    return (w * smooth) @ np.cos(phi[:, None] * np.arange(modes)) - 2 * harmonic / (pi * a)


def _rings(x, a, h, k, modes, order, finite_part):
    """Ring potentials G_m(x). Keep evaluation at a seam explicit."""
    t, w = gauss(order)
    s = np.hypot(x, h)
    at_cut = s == 0
    if at_cut.any() and not finite_part:
        raise ValueError("request a finite part or take a one-sided limit at an axial cut")
    scale = np.where(at_cut, a, s)[:, None] / np.sqrt(a * (a + h))
    # Map the rapid angular variation at theta~s/a into a bounded factor.
    q = np.arcsinh(pi / scale)
    phi = scale * np.sinh(q * t)
    jacobian = scale * q * np.cosh(q * t) / pi
    r = np.sqrt(s[:, None] ** 2 + 4 * a * (a + h) * np.sin(phi / 2) ** 2)
    weight = w * jacobian * np.exp(-1j * k * r) / r
    result = np.stack([(weight * np.cos(m * phi)).sum(1) for m in range(modes)], axis=-1)
    if at_cut.any():
        result[at_cut] = _constant(a, k, modes, order)
    return result


def moments(x, a, h, k, modes, *, order=48, terms=28, finite_part=False):
    """Fourier coefficients of the three primitives and ring potential."""
    if h < 0 or a <= 0 or k <= 0 or modes > 6:
        raise ValueError("expected an exterior approach and low angular order")
    flat = x.ravel()
    args = (flat, a, h, k, modes, order)
    primitive = _primitives(*args, terms)
    rings = _rings(*args, finite_part)
    return primitive.reshape(*x.shape, modes, 3), rings.reshape(*x.shape, modes)
