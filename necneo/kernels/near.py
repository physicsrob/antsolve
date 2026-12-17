"""Free-space near fields of ordinary wires and line charge density."""

import numpy as np
import torch

from .electric import electric
from .profile import NEC2
from .quadrature import integrate


def charge(g, abc, frequency_hz):
    """Center line charge density in C/m from the sine coefficient in A."""
    return 1j * abc[1] / (frequency_hz * g.wavelength)


def _magnetic(z, rho, h, profile):
    """HSFLX azimuthal responses. Reflection of z reverses the sine term."""
    k = profile.two_pi
    sign = torch.where(z < 0, -1, 1)
    z = abs(z)
    z1, z2 = z + h, z - h
    sine, cosine = torch.sin(k * h), torch.cos(k * h)
    h0 = integrate(z, rho, h, torch.zeros_like(z, dtype=torch.bool), profile, magnetic=True)
    r1, r2 = torch.hypot(z1, rho), torch.hypot(z2, rho)
    e1, e2 = torch.exp(-1j * k * r1), torch.exp(-1j * k * r2)
    t1, t2 = z1 * e1 / r1, z2 * e2 / r2
    scale = -1j / (2 * k * rho)
    hs = scale * (cosine * (e2 - e1) - 1j * sine * (t2 + t1))
    hc = scale * (-sine * (e2 + e1) - 1j * cosine * (t2 - t1))

    # Small-angle form beyond a segment end.
    small = (z2 >= 1e-7) & (rho < 1e-3 * z2)
    z2 = torch.where(small, z2, 1.0)
    e1, e2 = (cosine + 1j * sine) / z2**2, (cosine - 1j * sine) / z1**2
    t1 = k * (1 / z1 - 1 / z2)
    t2 = torch.exp(-1j * k * z) * rho / 25.13274123
    hs = torch.where(small, t2 * (t1 + (e1 + e2) * sine), hs)
    hc = torch.where(small, t2 * (-1j * t1 + (e1 - e2) * cosine), hc)
    return h0, sign * hs, hc


def fields(g, abc, points, *, order="legacy", kh=1.0, profile=NEC2):
    """Project physical currents onto Cartesian points in metres.

    Accept host geometry and return host arrays E in V/m and H in A/m.
    This projection covers off-axis points outside ordinary free-space wires.
    """
    if order != "legacy":
        raise ValueError("only legacy quadrature is supported")
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("expected finite Cartesian positions in metres")

    def real(value):
        return torch.as_tensor(value, device="cpu", dtype=torch.float64)

    u = real(g.direction)
    wavelength = real(g.wavelength)
    delta = real(points)[:, None, :] / wavelength - real(g.center)
    z = (delta * u).sum(-1)
    perpendicular = delta - z[..., None] * u
    h = real(g.length) / 2
    rho = torch.linalg.vector_norm(perpendicular, dim=-1)
    if (rho <= 1e-10).any() or ((rho < real(g.radius) * (1 - 1e-10)) & (abs(z) <= h)).any():
        raise ValueError("near-field observation on the axis or inside a wire")

    amplitudes = tuple(torch.as_tensor(v, device="cpu", dtype=torch.complex128) for v in abc)
    unit = perpendicular / rho[..., None]
    responses = electric(z, rho, h, torch.zeros_like(z, dtype=torch.bool), kh, profile)
    axial, radial = (
        sum(v * term for v, term in zip(amplitudes, basis)) for basis in zip(*responses)
    )
    e = (axial[..., None] * u + radial[..., None] * unit).sum(1)
    azimuthal = sum(v * term for v, term in zip(amplitudes, _magnetic(z, rho, h, profile)))
    hfield = (azimuthal[..., None] * torch.linalg.cross(u[None, ...], unit)).sum(1)
    return (e / wavelength).detach().numpy(), (hfield / wavelength).detach().numpy()
