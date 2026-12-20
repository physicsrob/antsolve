"""Independent tests from the static electric boundary condition and pressure."""

from math import pi

import torch

from .section import ETA, Section


def _angular_derivative(section: Section, i, u):
    """Derivative of physical-space potential along the metal, u = exp(i phi)."""
    disk = section.disks[i]
    point = disk.z + disk.a * u
    total = torch.zeros_like(u.real)
    for j, source in enumerate(section.disks):
        raw = source.project @ section.coefficients[j]
        if i == j:
            # Exact trace of the singular self integral, differentiated in phi.
            h = source.low
            phase = source.beta[1:h] * u.conj()[:, None] ** source.m[1:h]
            t = source.w * u.conj()[:, None]
            total += phase.imag @ raw[1:h] + (t / (1 - t)).imag @ raw[h:]
        else:
            d = point[:, None] - source.centers
            multipoles = source.beta * (source.a / d) ** source.m
            total -= (1j * disk.a * u[:, None] / d * multipoles).real @ raw
    return total


@torch.no_grad()
def diagnostics(section: Section, count=1024):
    """Tangential residual and electrostatic pressure prediction of dZ/dx.

    The first center moves one unit left, the second one unit right. All
    other centers and all radii remain fixed. Evaluate the potentials on
    an independent angular grid. Compare count with 2*count in narrow gaps.
    """
    phi = torch.arange(count, dtype=torch.float64) * (2 * pi / count)
    u = torch.exp(1j * phi)
    tangent, normal, pressure = 0.0, 0.0, 0.0
    for i, disk in enumerate(section.disks):
        f2 = section.profile(i, phi).square()
        tangent += _angular_derivative(section, i, u).square().mean() / disk.a
        normal += f2.mean() / disk.a
        if i < 2:
            pressure += (-1) ** i * (u.real * f2).mean() / disk.a
    return float(torch.sqrt(tangent / normal)), float(ETA / (2 * pi) * pressure)
