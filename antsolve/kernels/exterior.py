"""Line charge and current integrals for wire observations and local energy flux."""

from functools import cache
from math import pi

import numpy as np

from .profile import NEC2


@cache
def _rule():
    return np.polynomial.legendre.leggauss(12)


def _panels(z, rho2, h):
    """Bisect around a projected observation point in the physical source coordinate."""
    ids = np.arange(len(z))
    mid = np.zeros_like(z)
    while len(ids):
        axial = z[ids] - mid
        # Limit both electrical length and the distance ratio. Keep
        # bisecting only the intervals that approach the observation.
        divide = (h > 0.125) | (h * h > 0.16 * (rho2[ids] + axial * axial))
        keep = ~divide
        if keep.any():
            yield ids[keep], mid[keep], h[keep]
        h = h[divide] / 2
        mid = mid[divide]
        if np.any(mid + h == mid):
            raise ArithmeticError("exterior point too close to a wire axis")
        mid = np.concatenate((mid - h, mid + h))
        h = np.tile(h, 2)
        ids = np.tile(ids[divide], 2)


def _integrals(z, rho2, h, abc, nodes, weights):
    """Axial and radial E moments and the azimuthal H moment.

    Integrate the vector potential and line charge directly, with both
    endpoint charges. Lengths are normalized by the wavelength. Retain
    the transverse displacement outside the radial moments to keep a
    finite limit on the wire axis beyond either end.
    """
    k = NEC2.two_pi
    a, b, c = abc
    center = a + c
    out = np.zeros((len(z), 3), dtype=complex)
    for side in (-1, 1):
        dz = z - side * h
        r = np.sqrt(rho2 + dz**2)
        q = k * r
        phase = side * k * h
        current = center + b * np.sin(phase) - 2 * c * np.sin(phase / 2) ** 2
        end = side * current * (1 + 1j * q) * np.exp(-1j * q) / r**3
        out[:, 0] += dz * end
        out[:, 1] += end

    for i, mid, half in _panels(z, rho2, h):
        s = mid[:, None] + half[:, None] * nodes
        dz = z[i, None] - s
        r = np.sqrt(rho2[i, None] + dz**2)
        phase = k * s
        current = (
            center[i, None] + b[i, None] * np.sin(phase) - 2 * c[i, None] * np.sin(phase / 2) ** 2
        )
        slope = k * (b[i, None] * np.cos(phase) - c[i, None] * np.sin(phase))
        q = k * r
        g = half[:, None] * weights * np.exp(-1j * q) / r
        d = g * (1 + 1j * q) / r**2
        charge = -slope * d
        rows = np.column_stack(
            ((k * k * current * g + dz * charge).sum(1), charge.sum(1), (current * d).sum(1))
        )
        np.add.at(out, i, rows)
    return out.T


def _moments(z, rho2, half, abc):
    return _integrals(
        z.ravel(), rho2.ravel(), np.tile(half, len(z)), np.tile(abc, (1, len(z))), *_rule()
    ).reshape(3, *z.shape)


def components(z, rho2, half, abc):
    """Axial E, radial E/rho and azimuthal H/rho for each observer and wire.

    Project before summing so image coefficients, the observation radius
    and the magnetic-field convention still apply separately to each ray.
    The inputs and field components use wavelength units.
    """
    out = np.empty((3, *z.shape), dtype=complex)
    batch = max(1, 16384 // len(half))
    for first in range(0, len(z), batch):
        sl = slice(first, first + batch)
        out[:, sl] = _moments(z[sl], rho2[sl], half, abc)
    out[:2] *= -1j * NEC2.eta / (4 * pi * NEC2.two_pi)
    out[2] /= 4 * pi
    return out


def fields(geometry, abc, points_m):
    """Project currents without a far-field cutoff or a receiver-radius convention."""
    k = NEC2.two_pi
    length, center, direction, wavelength = (
        x.detach().numpy()
        for x in (geometry.length, geometry.center, geometry.direction, geometry.wavelength)
    )
    coeff = np.stack([x.detach().resolve_conj().numpy() for x in abc])
    e = np.empty_like(points_m, dtype=complex)
    h = np.empty_like(e)
    batch = max(1, 16384 // len(length))
    for first in range(0, len(points_m), batch):
        sl = slice(first, first + batch)
        d = points_m[sl, None, :] / wavelength - center
        z = np.einsum("ijk,jk->ij", d, direction)
        perp = d - z[..., None] * direction
        rho2 = np.einsum("ijk,ijk->ij", perp, perp)
        if np.any((rho2 == 0) & (np.abs(z) <= length / 2)):
            raise ValueError("exterior power needs points off the conductors")
        ez, er, ht = _moments(z, rho2, length / 2, coeff)

        def project(weight, vector):
            return np.sum(weight[..., None] * vector, axis=1)

        e[sl] = (-1j * NEC2.eta / (4 * pi * k * wavelength)) * (
            project(ez, direction) + project(er, perp)
        )
        h[sl] = project(ht, np.cross(direction, perp)) / (4 * pi * wavelength)
    return e, h
