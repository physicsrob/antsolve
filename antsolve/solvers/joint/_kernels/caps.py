"""Azimuthally uniform charge on annular tube ends.

Charge profiles and the near-ring Green function shared by all cap
kernels, and the interaction of two copies of the same dielectric end
face. No metal edge current.
"""

from math import exp, expm1, log1p, pi, sqrt

import numpy as np
from numba import njit

from . import kernel

_POLES = (0.0, 2.0, -3.0, 12.0, 64.0, -20.0)
_LEADING = -1 / (4 * pi * pi)  # thin limit of the ring distance derivative


@njit
def shapes(t, out):
    """Charge profiles in t=(r-a)/(b-a), integrated against a dt dphi/(2 pi).

    The last six are derivatives of t(1-t)/(1+c*t-min(0,c))^2.
    """
    if out.shape[0] < 7:
        raise ValueError("cap shape buffer too short")
    out[0] = 1.0
    for i in range(6):
        c = _POLES[i]
        h = 1 + (c * t if c >= 0 else -c * (1 - t))
        out[i + 1] = ((1 - 2 * t) * h - 2 * c * t * (1 - t)) / (h * h * h)


@njit
def ring(d2, product, k):
    """Azimuthal average of the real scalar Green function near a ring.

    R^2 = d^2 + 4 P sin^2(phi/2), Q = maximum R. Require 0 <= k Q <= 1.
    Return (value, distance, scale):
      value     mean of cos(kR)/(4 pi R)
      distance  d times partial derivative w.r.t. minimum distance d
      scale     2 P times partial derivative w.r.t. radius product P
    """
    Q2 = d2 + 4 * product
    Q = sqrt(Q2)
    w = k * Q
    # Written as a negation so that NaN fails.
    if not (d2 > 0 and product >= 0 and w >= 0 and w <= 1):
        raise ValueError("cap ring separation or phase limit")

    # Complete elliptic integrals K(m), E(m) by the arithmetic-geometric
    # mean. Compute m and 1-m separately, retaining the smaller of the two.
    m = 4 * product / Q2
    q2 = d2 / Q2
    a = 1.0
    b = sqrt(d2) / Q
    loss = m / 2  # 1-E/K
    power = 1.0  # 2^j, exact
    for _ in range(32):
        if not (a - b > 2e-16 * a):
            break
        c = (a - b) / 2
        mean = (a + b) / 2
        loss += power * c * c
        power *= 2
        b = sqrt(a * b)
        a = mean
    factor = 1 / (4 * pi * Q * a)  # K/(2 pi^2 Q)

    # J_n = mean[(R/Q)^(2n-1)] / mean[Q/R]. The n=0 distance
    # derivative uses q^2 J_{-1} = J_1. Track L_n=J_n-q^2 J_{n-1}
    # directly so the scale derivative remains accurate as P -> 0.
    prev = 1.0
    now = 1 - loss
    lateral = m - loss
    value = 1.0
    distance = -now
    scale = -loss
    coeff = 1.0
    if w > 0:
        for n in range(1, 11):
            p = 2 * n - 1
            coeff *= -w * w / (2 * n * p)
            value += coeff * now
            distance += p * coeff * q2 * prev
            scale += p * coeff * lateral
            # Integrated derivative of sin(phi) (R/Q)^p around the ring.
            lateral = (m * now + p * lateral) / (p + 2)
            prev = now
            now = q2 * now + lateral
    return factor * value, factor * distance, factor * scale


@njit
def _node(y, alpha, beta, span, inner, h, shape):
    """Radial point at log coordinate y. Fill shape, return (z, t, weight, radius)."""
    z = alpha / (1 + beta) * exp(y)
    t = alpha * expm1(y) / (1 + z)
    weight = span * z / ((1 + z) * (1 + z))
    shapes(t, shape)
    return z, t, weight, inner + h * t


@kernel
def cap_self(a, b, k, rule, derivative):
    """Return the 7x7 self block. rule holds Gauss nodes and weights on [0, 1].

    Raise ValueError for arguments outside the supported range or if a
    ring evaluation leaves its domain.
    """
    if not (a > 0 and b > a and k >= 0 and k * b <= 0.5):
        raise ValueError("invalid cap self arguments")
    if rule.shape[0] != 2 or not 0 < rule.shape[1] <= 320:
        raise ValueError("invalid cap self quadrature rule")
    n = rule.shape[1]
    x = rule[0]
    w = rule[1]

    # Normalize lengths by b. In y=log[(t+alpha)/(1+beta-t)] both
    # endpoint profiles and the smaller radius are resolved uniformly.
    h = (b - a) / b
    inner = a / b
    alpha = min(1 / 64, inner / h)
    beta = 1 / 20
    width = log1p(1 / alpha) + log1p(1 / beta)
    span = 1 + alpha + beta
    kb = k * b

    # One triangle in the two y coordinates. The ring kernel is
    # logarithmic in the difference, which we take proportional to u^6.
    # Evaluate the gap directly even if the two rounded t values agree.
    total = np.zeros((7, 7))
    # As h -> 0, the ring distance term tends to -1/(4 pi^2). Its constant
    # part integrates to zero against every shape except the first. Remove
    # it before division by h, restoring its exact mean only in entry (0,0).
    if derivative:
        total[0, 0] = _LEADING / h
    ps = np.empty(7)
    qs = np.empty(7)
    for i in range(n):
        u = x[i]
        cube = u * u * u
        delta = width * cube * cube
        remaining = width - delta
        jac = w[i] * 6 * width * cube * u * u * remaining
        step = span * expm1(delta)
        for j in range(n):
            y = remaining * x[j]
            pz, pt, pw, pr = _node(y, alpha, beta, span, inner, h, ps)
            qz, qt, qw, qr = _node(y + delta, alpha, beta, span, inner, h, qs)
            gap = h * step * pz / ((1 + pz) * (1 + qz))
            value, distance, scale = ring(gap * gap, pr * qr, kb)
            # In physical units d=(b-a)|t-t'| and P=rr'. Both points
            # move under the derivative. The measure contributes a^2.
            if derivative:
                value = (distance - _LEADING) / h + 0.5 * scale * (pt / pr + qt / qr)
            weight = jac * w[j] * pw * qw * value
            for r in range(7):
                for s in range(r + 1):
                    total[r, s] += weight * (ps[r] * qs[s] + ps[s] * qs[r])

    factor = inner * (inner if derivative else a)
    out = np.empty((7, 7))
    for r in range(7):
        for s in range(r + 1):
            value = factor * total[r, s]
            out[r, s] = value
            out[s, r] = value
    return out
