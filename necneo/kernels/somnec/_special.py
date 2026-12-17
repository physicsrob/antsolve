"""SOMNEC's series, asymptotic expansions and short cosine transitions."""

import cmath
import math

from ..profile import NEC2


def _coefficients():
    # A1 through A4 in BESSEL and HANKEL. Both routines choose a fixed
    # truncation length per integer band of |z|^2.
    psi = -0.5772156649
    for k in range(1, 25):
        psi += 1.0 / k
        yield -0.25 / (k * k), 1.0 / (k + 1), 2 * psi, (2 * psi + 1.0 / (k + 1)) / (k + 1)


def _terms(band, hankel):
    estimate = 1.0
    for i, (a1, _, a3, _) in enumerate(_COEFF, 1):
        estimate = -estimate * band * a1
        if estimate * (a3 if hankel else 1) < 1e-6:
            return _COEFF[:i]
    return _COEFF


_COEFF = tuple(_coefficients())
_BESSEL = tuple(_terms(i, False) for i in range(1, 39))
_HANKEL = tuple(_terms(i, True) for i in range(1, 18))


def _series(z, band, hankel):
    j0 = jp = term = 1 + 0j
    y0 = yp = 0j
    zz = z * z
    for a1, a2, a3, a4 in (_HANKEL if hankel else _BESSEL)[band]:
        term = term * a1 * zz
        j0 += term
        jp += a2 * term
        if hankel:
            y0 += a3 * term
            yp += a4 * term
    jp *= -0.5 * z
    if not hankel:
        return j0, jp
    log = cmath.log(0.5 * z)
    y0 = (2 * j0 * log - y0) / NEC2.pi + 0.3674669052
    yp = (2 / z + 2 * jp * log + 0.5 * yp * z) / NEC2.pi - 0.0245785095 * z
    return j0 + 1j * y0, jp + 1j * yp


def _asymptotic(z, hankel):
    u = 1 / z
    uu = u * u
    p0 = 1 + (0.1121520996 * uu - 0.0703125) * uu
    p1 = 1 + (0.1171875 - 0.1441955566 * uu) * uu
    q0 = (0.0732421875 * uu - 0.125) * u
    q1 = (0.375 - 0.1025390625 * uu) * u
    phase = cmath.exp(1j * (z - 0.7853981635))
    if hankel:
        factor = phase * cmath.sqrt(u) * 0.7978845608
        return factor * (p0 + 1j * q0), 1j * factor * (p1 + 1j * q1)
    inv = 1 / phase
    c, s = 0.5 * (phase + inv), 0.5j * (inv - phase)
    factor = 0.7978845608 * cmath.sqrt(u)
    return factor * (p0 * c - q0 * s), -factor * (p1 * s + q1 * c)


def cylindrical(z: complex, hankel: bool) -> tuple[complex, complex]:
    """Return H0 of the first kind or J0, and the derivative with respect to z."""
    norm = (z * z.conjugate()).real
    if hankel:
        if norm == 0:
            raise ValueError("Hankel function undefined at zero")
        low, high, start = 16.0, 16.81, 4.0
    else:
        if norm <= 1e-12:
            return 1 + 0j, -0.5 * z
        low, high, start = 36.0, 37.21, 6.0
    if norm > high:
        return _asymptotic(z, hankel)
    value, derivative = _series(z, int(norm), hankel)
    if norm <= low:
        return value, derivative
    a, b = _asymptotic(z, hankel)
    w = math.cos((math.sqrt(norm) - start) * 31.41592654)
    return (
        0.5 * (value * (1 + w) + a * (1 - w)),
        0.5 * (derivative * (1 + w) + b * (1 - w)),
    )
