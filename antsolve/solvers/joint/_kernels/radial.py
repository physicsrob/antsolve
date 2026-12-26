"""Radial factors of the scalar Green function and its derivatives."""

from math import cos, sin, sqrt

from numba import njit


@njit
def radial(k, weight, r2, magnetic, derivative):
    """Return weight * (g, h, q) at squared distance r2 > 0.

    With G = exp(-j k r)/r and d = x-y, G = g, grad G = h d and
    Hess G = h Id + q d d^T. h is formed if magnetic or derivative, q if
    both; unused terms are 0j.
    """
    if not r2 > 0:
        raise ValueError("coincident source and field points")
    r = sqrt(r2)
    u = k * r
    v = u * u
    c = cos(u)
    s = sin(u)
    w = weight / r
    g = complex(w * c, -w * s)
    h = 0j
    q = 0j
    # Protect the small imaginary parts for kr << 1 by their Taylor series.
    if magnetic or derivative:
        if u < 0.03:
            im = u * v * (1 / 3 - v * (1 / 30 - v * (1 / 840 - v / 45360)))
        else:
            im = s - u * c
        h = complex(-c - u * s, im) * (w / r2)
    if magnetic and derivative:
        if u < 0.03:
            im = u * v * v * (-1 / 15 + v * (1 / 210 - v / 7560))
        else:
            im = (v - 3) * s + 3 * u * c
        q = complex((3 - v) * c + 3 * u * s, im) * (w / (r2 * r2))
    return g, h, q
