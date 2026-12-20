"""Azimuthally integrated 3D free-space Green dyads in millimetres."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.special import ellipe, ellipkm1

from experiments.physics.attachment.cavity import _pair_rule


@lru_cache(None)
def rule(order, relation):
    """Two line coordinates. Cluster at shared corners and at the self diagonal."""
    return _pair_rule(order, relation)


def rings(k, r, s, d2):
    """Return G0, G1, h1 and h0-h1 with grad G = h (x-y).

    Subscripts are cosine moments in the relative azimuth. d2 is the
    minimum squared separation. Both radii and d2 must be positive.
    """
    d2, r, s = np.broadcast_arrays(d2, r, s)
    b = 2 * r * s
    a = d2 + b
    near = b > 0.12 * a
    result = np.empty((4, *d2.shape), dtype=complex)

    # Smooth, well-separated rings. Sixteen equispaced angles paired by
    # reflection suffice here since b/a <= 0.12.
    c = np.cos(pi * (np.arange(8) + 0.5) / 8)
    R2 = a[~near, None] - b[~near, None] * c
    R = np.sqrt(R2)
    g = np.exp(-1j * k * R) / R
    h = -(1 + 1j * k * R) * g / R2
    result[:, ~near] = np.array([g.sum(1), g @ c, h @ c, h @ (1 - c)]) / 8

    # For nearby rings expand exp(-jkR) only. Integrate each power of R
    # around the full circle, retaining the static singularities exactly.
    a, b, d2 = a[near], b[near], d2[near]
    far2 = a + b
    if np.any(abs(k) ** 2 * far2 > 0.2**2):
        raise ValueError("expand the near-ring Taylor series for this frequency")
    moment = {
        -1: 2 / pi * ellipkm1(d2 / far2) / np.sqrt(far2),
        0: 1.0,
        1: 2 / pi * ellipe(2 * b / far2) * np.sqrt(far2),
    }
    moment[-3] = moment[1] / (far2 * d2)
    # moment[p] = <R^p>, cosine[p] = <cos(phi) R^p>. Integrate the derivative
    # of sin(phi) R^p around one full turn to advance the recurrence.
    moment[2] = a
    for p in range(1, 11):
        moment[p + 2] = (2 * (p + 1) * a * moment[p] - p * far2 * d2 * moment[p - 2]) / (p + 2)
    cosine = {p: (a * moment[p] - moment[p + 2]) / b for p in range(-1, 11)}
    difference = (moment[-1] - moment[1] / far2) / b
    g0, g1 = moment[-1].astype(complex), cosine[-1].astype(complex)
    h1, hd = (difference - moment[-3]).astype(complex), -difference.astype(complex)
    scale = 1
    for n in range(1, 12):
        scale *= -1j * k / n
        g0 += scale * moment[n - 1]
        g1 += scale * cosine[n - 1]
        if n >= 2:
            h1 += (n - 1) * scale * cosine[n - 3]
            hd += (n - 1) * scale * (moment[n - 3] - cosine[n - 3])
    result[:, near] = [g0, g1, h1, hd]
    return result / (4 * pi)


def source_self(k, gap, b, c, order):
    """Integral of G over two uniform current cylinders, unit axial flux.

    Radial separation has density proportional to the overlap of the two
    disks. Axial separation has a triangular distribution. Resolve the
    simultaneous zero by splitting a unit square along its diagonal.
    """
    u, v, w = rule(order, "apart")
    lo, hi = abs(b - c), b + c

    def term(r, dr, z, jacobian, plateau):
        if plateau:
            area = pi * min(b, c) ** 2
        else:
            x = (r * r + b * b - c * c) / (2 * r * b)
            y = (r * r + c * c - b * b) / (2 * r * c)
            area = (
                b * b * np.arccos(x)
                + c * c * np.arccos(y)
                - np.sqrt((hi - r) * (hi + r) * (r - lo) * (r + lo)) / 2
            )
        R = np.hypot(r, z)
        # 2 pi r dr, 2(gap-z)dz and 1/(4 pi R).
        return w @ (r * dr * (gap - z) * area * np.exp(-1j * k * R) / R * jacobian)

    total = 0j
    for a, t in ((u, u * v), (u * v, u)):
        if lo:
            total += term(lo * a, lo, gap * t, gap * u, True)
        else:
            angle = pi * a / 2
            total += term(hi * np.sin(angle), hi * pi / 2 * np.cos(angle), gap * t, gap * u, False)
    if lo:
        r = lo + (hi - lo) * np.sin(pi * u / 2) ** 2
        total += term(r, (hi - lo) * pi / 2 * np.sin(pi * u), gap * v, gap, False)
    return total / (pi * pi * b * b * c * c)
