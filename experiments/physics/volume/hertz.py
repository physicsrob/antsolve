"""Near-excitation control. External electric point dipoles beside a sphere."""

import numpy as np
from scipy.special import spherical_jn, spherical_yn

from .sphere import coefficients
from .wave import _sources


def series(k, radius, gap, eps, terms=58):
    """Scattered E at axial and transverse sources, divided by p/epsilon_0."""
    n, a, b = coefficients(k * radius, eps, terms)
    y = k * (radius + gap)
    h = spherical_jn(n, y) - 1j * spherical_yn(n, y)
    dh = spherical_jn(n, y, derivative=True) - 1j * spherical_yn(n, y, derivative=True)
    w = (1j * k**3 / (4 * np.pi)) * (2 * n + 1)
    axial = w @ (n * (n + 1) * a * (h / y) ** 2)
    tangent = (w / 2) @ (a * (dh + h / y) ** 2 + b * h**2)
    return np.array([axial, tangent])


def electrostatic(radius, gap, eps, terms=200):
    """Independent Laplace limit from the dielectric sphere multipoles."""
    n = np.arange(1, terms + 1)
    r = radius + gap
    gamma = (eps - 1) * n / (n * (eps + 1) + 1)
    w = gamma * (radius / r) ** (2 * n + 1) / (4 * np.pi * r**3)
    return np.array([w @ ((n + 1) ** 2), w @ (n * (n + 1) / 2)])


def incident(cube, gap, order=3):
    """Voxel averages for p/epsilon_0 = 1 along z and x, source on +z."""
    if gap <= 0:
        raise ValueError("positive separation required")
    n = cube.n**3
    pol = np.eye(3)[:, [2, 0]]
    centers = cube.points - np.array([0, 0, cube.side / 2 + gap])
    out = np.empty((n, 3, 2), complex)
    near = np.linalg.norm(centers, axis=1) < 4 * cube.h
    for select, p in ((~near, order), (near, order + 3)):
        offsets, weight = _sources(p)
        indices = np.flatnonzero(select)
        for start in range(0, len(indices), 256):
            idx = indices[start : start + 256]
            d = centers[idx, None] + cube.h * offsets
            r = np.linalg.norm(d, axis=2)
            u = d / r[..., None]
            q = cube.k * r
            g = weight * np.exp(-1j * q) / (4 * np.pi * r**3)
            a = (g * (q**2 - 1 - 1j * q)).sum(axis=1)
            b = g * (3 + 3j * q - q**2)
            out[idx] = a[:, None, None] * pol + np.einsum("ij,ijb,ijc->ibc", b, u, u @ pol)
    return out


def reaction(cube, chi, slope, inc):
    """Scattered G_zz, G_xx and each material slope by reciprocal projection."""
    m, e = cube.solve(inc, chi)
    g = (cube.eta / (1j * cube.k)) * (inc * m).sum(axis=(0, 1))
    dg = cube.dv * (e * (slope @ e)).sum(axis=(0, 1))
    return g, dg
