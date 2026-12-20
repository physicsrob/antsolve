"""Sphere controls for separating dielectric response errors from grid bias."""

import numpy as np
from scipy.special import spherical_jn, spherical_yn


def coefficients(x, eps, terms):
    """Electric and magnetic Mie coefficients for size x = k a and outgoing h^(2)."""
    n = np.arange(1, terms + 1)
    m = np.sqrt(complex(eps))
    y = m * x

    def riccati(f, z):
        b = f(n, z)
        return z * b, b + z * f(n, z, derivative=True)

    s, ds = riccati(spherical_jn, x)
    t, dt = riccati(spherical_jn, y)
    v, dv = riccati(spherical_yn, x)
    h, dh = s - 1j * v, ds - 1j * dv
    a = (m * t * ds - s * dt) / (m * t * dh - h * dt)
    b = (t * ds - m * s * dt) / (t * dh - m * h * dt)
    return n, a, b


def efficiencies(x, eps, terms=20):
    """Mie extinction, absorption and scattering Q for plane illumination."""
    n, a, b = coefficients(x, eps, terms)
    w = 2 * (2 * n + 1) / x**2
    ext = w @ (a + b).real
    scat = w @ (abs(a) ** 2 + abs(b) ** 2)
    return np.array([ext, ext - scat, scat])


def fractions(cube, samples=1):
    """Approximate occupancy of a centered inscribed sphere by midpoint samples."""
    r = np.linalg.norm(cube.points, axis=1)
    a = cube.side / 2
    fraction = np.array(r <= a, float)
    if samples == 1:
        return fraction
    cut = np.flatnonzero(abs(r - a) < np.sqrt(3) * cube.h / 2)
    t = cube.h * ((np.arange(samples) + 0.5) / samples - 0.5)
    offsets = np.stack(np.meshgrid(t, t, t, indexing="ij"), -1).reshape(-1, 3)
    for block in np.array_split(cut, 1 + len(cut) * len(offsets) // 100000):
        d = cube.points[block, None, :] + offsets
        fraction[block] = np.mean((d**2).sum(-1) <= a**2, axis=1)
    return fraction


def mixture(cube, eps, fraction, *, derivative=False):
    """Flat-interface mixture or its derivative w.r.t. the bulk permittivity."""
    parallel = 1 + fraction * (eps - 1)
    normal = 1 / (1 - fraction + fraction / eps)
    r = np.linalg.norm(cube.points, axis=1)
    u = cube.points / np.where(r == 0, 1, r)[:, None]
    if derivative:
        a, b = fraction, fraction * ((normal / eps) ** 2 - 1)
    else:
        a, b = parallel - 1, normal - parallel
    return a[:, None, None] * np.eye(3) + np.einsum(
        "n,ni,nj->nij", b, u, u
    )
