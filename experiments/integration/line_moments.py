"""Source moments on a short interval and their analytical first derivatives.

Here x is the pair of longitudinal endpoint coordinates relative to the
projection p. Hold x fixed when differentiating the harmonic phase p.
"""

from math import factorial

import torch


def difference(values):
    return values[:, 1] - values[:, 0]


def _constant(x, b2, r, H, *, derivative):
    """Sum exp(-iR)/R. The same moments give the integral of exp(-iR)."""
    prev = H
    curr = difference(x)
    value = torch.complex(H, -curr)
    plain = curr
    power = r
    for j in range(2, 25):
        moment = (difference(x * power) + (j - 1) * b2 * prev) / j
        term = ((-1j) ** j / factorial(j)) * moment
        value = value + term
        if derivative:
            plain = plain + (1j * j) * term
        power = power * r
        prev, curr = curr, moment
    return value, plain


def _entire(y):
    """Entire part of Ci(y) - i Si(y), with even and odd powers paired."""
    y2 = y.square()
    value = 0
    for j in range(32, 0, -2):
        sign = (-1) ** (j // 2)
        coefficient = complex(sign / (j * factorial(j)), sign / ((j - 1) * factorial(j - 1)))
        value = value * y2 + coefficient
    return torch.complex(value.real * y2, value.imag * y)


def _harmonics(x, p, r, H):
    """Integrals of G times cos(t), sin(t), using two traveling waves."""
    phase = torch.exp(1j * p)
    plus = phase * (H - difference(_entire(r - x)))
    minus = phase.conj() * (H + difference(_entire(r + x)))
    return (plus + minus) / 2, (plus - minus) / (2j)


def source_moments(x, p, b2, r, H, green, *, harmonics, analytic):
    """Return J0 and optionally Jcos, Jsin for the supplied geometry.

    The analytical option supplies the first variation explicitly. Differentiating
    the series themselves is an independent control and supports higher derivatives.
    """
    inputs = x, p, b2
    if analytic:
        analytic = (torch.is_grad_enabled() and any(q.requires_grad for q in inputs)) or any(
            torch.autograd.forward_ad.unpack_dual(q).tangent is not None for q in inputs
        )
    if analytic:
        x, p, b2, r, H, green = (q.detach() for q in (x, p, b2, r, H, green))
    J, plain = _constant(x, b2, r, H, derivative=analytic)
    if harmonics:
        C, D = _harmonics(x, p, r, H)
    if analytic:
        # Each increment vanishes in value. Its differential is the
        # physical motion, including in forward AD. Gradients are first order.
        dx, dp, db2 = (q - q.detach() for q in inputs)
        edge = green * dx
        dl = db2 / (2 * b2)
        J = J + difference(edge) - (difference(x * green) + 1j * plain) * dl
        if harmonics:
            # dJ at fixed x has independent phase and log b contributions.
            t = x + p[:, None]
            co, sn = t.cos(), t.sin()
            c = difference(torch.complex(-x * co, -r * sn) * green)
            d = difference(torch.complex(-x * sn, r * co) * green)
            dC = difference(edge * co) - D * dp + c * dl
            dD = difference(edge * sn) + C * dp + d * dl
            C, D = C + dC, D + dD
    return (J, C, D) if harmonics else J
