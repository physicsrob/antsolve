"""Integrate axial Poynting flux and jacket heat without using the attenuation relation."""

from math import pi

import numpy as np
from scipy.special import roots_legendre

from .collocation import A, B, CENTERS, K, Mode, Pair, Samples


def cells(order, radius, side):
    """Polar patches in one half-space. Reflection in y=0 doubles the weights."""
    u, w = roots_legendre(order)
    u = (u + 1) / 2
    w = w / 2

    def patch(r, jacobian, cut):
        span = pi - cut
        start = cut if side == 0 else np.zeros(order)
        theta = start[:, None] + span[:, None] * u
        location = CENTERS[side] + r[:, None] * np.exp(1j * theta)
        weight = (2 * w * jacobian * r * span)[:, None] * w
        return location.ravel(), theta.ravel(), weight.ravel()

    # Both complete semicircles belong to this wire's half-space.
    for lo, hi in ((A, B), (B, 0.5)):
        yield patch(lo + (hi - lo) * u, hi - lo, np.zeros(order))
    # Beyond r=0.5 restrict each arc to its own side of x=0.
    span = np.arccosh(2 * radius)
    t = span * u
    yield patch(0.5 * np.cosh(t), 0.5 * span * np.sinh(t), np.arctan(np.sinh(t)))


def power(pair: Pair, mode: Mode, order, lengths):
    """Normalize peak-phasor powers by eta0 times squared left core current."""
    radius = lengths / (K * np.sqrt(mode.p**2 - 1)).real
    axial = np.zeros(3)
    heat = np.zeros(2)
    for i in range(2):
        for j, (targets, angle, weight) in enumerate(cells(order, radius, i)):
            jacket = j == 0
            sources = pair.coats[i] if jacket else pair.air
            eps = pair.materials[i] if jacket else 1
            index = i + 1 if jacket else 0
            field = Samples(sources, targets, angle).fields(mode.p, eps)
            f = field.apply(mode.coefficients[index])
            # The omitted transverse field factors -j/k0 cancel the same factors
            # in the current normalization, leaving 1/(2 (2 pi)^2).
            w = weight / (8 * pi**2)
            axial[index] += w @ (f.er * f.ht.conj() - f.et * f.hr.conj()).real
            if jacket:
                magnitude = abs(f.er) ** 2 + abs(f.et) ** 2 + abs(K * f.ez) ** 2
                heat[i] -= K * eps.imag * (w @ magnitude)
    attenuation = -K * mode.p.imag
    return dict(
        order=order,
        lengths=lengths,
        radius=radius,
        air=axial[0],
        jacket1=axial[1],
        jacket2=axial[2],
        heat1=heat[0],
        heat2=heat[1],
        attenuation=attenuation,
        flux_attenuation=heat.sum() / (2 * axial.sum()),
    )
