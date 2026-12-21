"""Independent Coulomb integration of the prescribed charge in homogeneous air."""

from math import pi

import numpy as np
from scipy.special import ellipe, ellipkm1, roots_legendre


def potential(radius, m, order):
    """Coefficients g and h at unit sheet radius, using no field expansion."""
    if m not in (0, 1):
        raise ValueError("Coulomb control uses m=0 or 1")
    theta = np.arange(2 * order) * (pi / order)
    r = radius + np.cos(theta)
    # At angular separation d the distance squared is
    # 4 sin²(d/2) + 4 r r' sin²(phi/2). Resolve its logarithmic ring integral.
    z, w = roots_legendre(order)
    u = (z + 1) / 2
    d = np.pi * u**6
    jac = 3 * pi * w * u**5
    d = np.r_[-d, d]
    jac = np.tile(jac, 2)
    source = radius + np.cos(theta[:, None] + d)
    chord = 4 * np.sin(d / 2) ** 2
    length2 = chord + 4 * r[:, None] * source
    q = chord / length2
    kernel = ellipkm1(q)
    if m == 1:
        kernel = ((1 + q) * kernel - 2 * ellipe(1 - q)) / (1 - q)
    trace = (kernel / np.sqrt(length2) * source) @ jac / pi
    return np.mean(trace * r) / radius, 2 * np.mean(trace * np.cos(theta))
