"""Source-radius reduction for a uniform current cylinder inside the gap."""

from math import pi

import numpy as np
from scipy.special import j0, j1, roots_legendre

from .meridian import ETA


def jinc(x):
    """Average of J0 across a disk."""
    x = np.asarray(x)
    return np.divide(2 * j1(x), x, out=np.ones_like(x, dtype=float), where=x != 0)


def transformer(k, gap, b):
    """Return voltage ratio and series impedance in ohms, lengths in radii."""
    x, w = roots_legendre(20)

    def integral(lo, hi):
        r = lo + (hi - lo) * (1 + x) / 2
        s = np.minimum(r, b)
        moment = (s / b) ** 2 * jinc(k * s)
        return (hi - lo) / 2 * (w @ ((moment / j0(k * r)) ** 2 / r))

    t = jinc(k * b) / j0(k)
    internal = integral(0, b) + integral(b, 1)
    return t, 1j * ETA * k * gap / (2 * pi) * internal


def translate(result, b):
    """Predict impedance for another source radius, unchanged metal and load."""
    t, z = transformer(result.k, result.gap, result.b)
    target, series = transformer(result.k, result.gap, b)
    return series + (target / t) ** 2 * (1 / result.y - z)
