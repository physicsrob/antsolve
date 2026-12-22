"""Differentiable round-wire impedance and controls in ohms per metre."""

from math import pi, sqrt

import torch

from antsolve.kernels import NEC2
from antsolve.kernels.loads import _internal

SPEED = 1e6 * NEC2.speed_mhz
ZINT_SCALE = 2368.705
MU0 = 4e-7 * pi
RADIUS = 1e-3
SIGMA = 58e6


def frequency(u):
    """Frequency in Hz at one historical dimensionless argument."""
    return u**2 * SPEED / (RADIUS**2 * SIGMA * ZINT_SCALE)


def shipped(f, a, sigma):
    """LD 5 for one metre of wire, with the usual wavelength normalization."""
    wave = SPEED / f
    return _internal(sigma * wave, a / wave) / wave


def _asymptotic(order):
    # Q = I0/I1 satisfies Q' = 1 - Q**2 + Q/z. Match powers of 1/z.
    c = [1.0]
    for n in range(1, order + 1):
        c.append((n * c[-1] - sum(c[k] * c[n - k] for k in range(1, n))) / 2)
    return c


_COEFFICIENTS = _asymptotic(16)


def factor(t):
    """Z'/Rdc for a nonnegative float64 tensor t = omega * mu * sigma * a**2."""
    # z I0/I1 = 2 + z^2/(4 + z^2/(6 + ...)). Work in t for a finite slope at DC.
    w = 1j * t.clamp(max=48**2)
    fraction = 0
    for k in range(64, 1, -1):
        fraction = w / (2 * k + fraction)
    low = 1 + fraction / 2

    # Avoid evaluating a reciprocal or a square root derivative at zero.
    z = (1 + 1j) * torch.sqrt(t.clamp(min=32**2) / 2)
    ratio = 0
    for c in reversed(_COEFFICIENTS):
        ratio = c + ratio / z
    high = z * ratio / 2

    # Weight and first two derivatives agree at both ends of the overlap.
    p = ((t - 32**2) / (48**2 - 32**2)).clamp(0, 1)
    weight = p**3 * (10 + p * (6 * p - 15))
    return (1 - weight) * low + weight * high


def matched(f, a, sigma):
    """Diffusion at ZINT's argument and amplitude to isolate approximation errors."""
    t = ZINT_SCALE * f * sigma * a**2 / SPEED
    return 2 * sqrt(60 / ZINT_SCALE) * factor(t) / (sigma * a**2)


def physical(f, a, sigma):
    """Diffusion with omega = 2 pi f and nominal nonmagnetic permeability."""
    t = 2 * pi * MU0 * f * sigma * a**2
    return factor(t) / (pi * sigma * a**2)
