"""Axial magnetic response on a uniformly driven circular turn, for research only.

The current coefficients and voltage are bare metal data. No loaded
fields are needed to predict the corrections. See curvature.md.
"""

from math import pi

import numpy as np
import torch


def _square(value):
    """The pairs use a bilinear reaction and a Hermitian field norm."""
    return torch.stack((value**2, value.abs() ** 2))


def _wall(a, b, curve, u, current, k, steps):
    """March w = sqrt(h) A_phi and its log-radius derivative through air."""
    m = len(current)
    mode = torch.arange(m + 1, dtype=torch.float64)
    angle = torch.arange(48, dtype=torch.float64) * (2 * pi / 48)
    cosine = torch.cos(angle)
    basis = torch.cos(angle[:, None] * mode).to(current.dtype)
    norm = current.new_tensor([1] + [0.5] * m)
    project = basis.T / (len(angle) * norm[:, None])
    h = 1 + curve * a * cosine
    # The bore's leading wave term has log-radius derivative -(ka)^2 u/2.
    # The metal contributes the jump; the metric gives the remaining term.
    initial = u / torch.sqrt(h)
    flux = (1 + basis[:, 1:] @ current) / (2 * pi)
    derivative = -torch.sqrt(h) * flux - 0.5 * initial * (1 - 1 / h + (k * a) ** 2)
    zero = torch.zeros_like(norm)
    y = torch.stack((project @ initial, project @ derivative, zero, zero))
    ds = torch.log(b / a) / steps

    def rhs(i, state):
        field, slope = state[:2]
        r = a * torch.exp(ds * i)
        q = r * curve
        potential = 0.75 * q**2 / (1 + q * cosine) ** 2 - (k * r) ** 2
        acceleration = mode.square() * field + project @ (potential * (basis @ field))
        work = _square(field) * (2 * r**2 / (b**2 - a**2))
        return torch.cat((torch.stack((slope, acceleration)), work))

    for i in range(steps):
        d1 = rhs(i, y)
        d2 = rhs(i + 0.5, y + ds * d1 / 2)
        d3 = rhs(i + 0.5, y + ds * d2 / 2)
        d4 = rhs(i + 1, y + ds * d3)
        y = y + ds * (d1 + 2 * (d2 + d3) + d4) / 6
    return y[2:] @ norm


def _projected(a, b, curve, u, first):
    """Existing angular projection in the uniform-drive case, order four."""
    d = b / a
    mean = 2 * (b + a * a / (a + b)) / 3
    variance = (a**2 + b**2) / 2 - mean**2
    # Area means of h cos(n theta) cos(m theta), after minimizing
    # the radial variation of the angular mean at fixed integral.
    diag = b.new_tensor([1, 0.5, 0.5, 0.5, 0.5])
    diag = diag - curve**2 * variance * b.new_tensor([0, 0.25, 0, 0, 0])
    cross = curve * mean * b.new_tensor([0.5, 0.25, 0.25, 0.25])
    gram = torch.diag(diag) + torch.diag(cross, 1) + torch.diag(cross, -1)
    constant = (torch.log(d) / (1 - d**-2) - 0.5) / (2 * pi)
    drop = (1 - 3 / (1 + d + d**2)) / (8 * pi)
    source = torch.stack((u - constant, -first * mean / a * drop))
    source = torch.cat((source, u.new_zeros(3)))
    response = torch.linalg.solve(gram.to(source.dtype), source)
    return torch.stack((source @ response, (source.conj() @ response).real))


def _feedback(a, b, k, chi, u):
    """Second reaction of the straight mean through log(max(r,s)/a)."""
    x, w = np.polynomial.legendre.leggauss(24)
    width = torch.log(b / a)
    t = width * torch.from_numpy((x + 1) / 2)
    alpha = 1 / (2 * pi)
    mean = u - alpha * (width / (1 - (a / b) ** 2) - 0.5)
    # Primitive from a to a exp(t) with normalized cross-sectional area.
    partial = torch.expm1(2 * t) * (u + alpha / 2) - alpha * t * torch.exp(2 * t)
    partial = partial / ((b / a) ** 2 - 1)
    integrand = _square(mean)[:, None] - _square(partial)
    integral = (integrand @ torch.from_numpy(w).to(u.dtype)) * (width / 2)
    multiplier = torch.stack((chi, 2 * chi.real))
    return -alpha * integral * multiplier * k**2 * pi * (b**2 - a**2)


def terms(a, b, curve, k, eps, voltage, harmonics, *, steps=48):
    """Return straight profile, curvature increment and projected air moments.

    Normalize total metal current to one ampere. Voltage is the unloaded
    impedance divided by j eta k L. Harmonics are the first nonconstant
    cosine coefficients of the ring current with angle zero outwards.
    """
    b = torch.as_tensor(b, dtype=torch.float64)
    u = torch.as_tensor(voltage, dtype=torch.complex128)
    current = torch.as_tensor(harmonics, dtype=torch.complex128)
    chi = torch.as_tensor(eps, dtype=torch.complex128) - 1
    projection = _projected(a, b, curve, u, current[0])
    difference = _wall(a, b, curve, u, current, k, steps) - projection
    flat = _wall(a, b, 0, u, torch.zeros_like(current), k, steps) - _projected(a, b, 0, u, 0)
    return flat + _feedback(a, b, k, chi, u), difference - flat, projection


def prediction(a, b, radius, k, eps, bare, harmonics, *, steps=48):
    """Series correction in ohms and dielectric heat change at one ampere."""
    length = 2 * pi * radius
    factor = 376.73 * k * length
    u = bare / (1j * factor)
    values = terms(a, b, 1 / radius, k, eps, u, harmonics, steps=steps)
    scale = factor * pi * k**2 * (b**2 - a**2)
    chi = eps - 1

    def change(term):
        return 1j * chi * scale * term[0], -0.5 * chi.imag * scale * term[1].real

    flat, bend, projection = values
    slopes = 1j * scale * projection[0], 0.5 * scale * projection[1].real / abs(bare) ** 2
    return change(flat), change(bend), slopes
