"""Spherical waves matched across all interfaces, with an interface derivative.

Use exp(+j omega t), outgoing h^(2), unity permeability and air outside.
This small transfer calculation is for moderate arguments and layer counts.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import spherical_jn, spherical_yn

K = 2 * np.pi * 900 / 299.8
RADII = (0.04, 0.07, 0.10)
EPS = (2, 4, 6)


@dataclass(frozen=True)
class Response:
    """Normalized cross sections, complex backscatter in m and its radius slope."""

    ext: float
    absorb: float
    scatter: float
    far: complex
    slope: complex


def _state(k, radius, n, index, electric):
    """Columns for Riccati j and y, plus their derivatives in metres."""
    z = k * radius * index
    ric, dric = [], []
    for fun in (spherical_jn, spherical_yn):
        b = fun(n, z)
        ric.append(z * b)
        dric.append(b + z * fun(n, z, derivative=True))
    u, v = np.stack(ric, axis=-1), np.stack(dric, axis=-1)
    # A nonmagnetic shell has two traces, radial u and a weighted u'.
    w = 1 / index if electric else index
    dv = (n * (n + 1) / z**2 - 1)[:, None] * u
    return np.stack((u, w * v), axis=-2), k * index * np.stack((v, w * dv), axis=-2)


def coefficients(k, radii, eps, n, moving, electric):
    """Match a regular wave in the core to a pair of waves in each shell."""
    index = np.sqrt(np.asarray((*eps, 1), complex))
    c = np.zeros((len(n), 2, 1), complex)
    c[:, 0] = 1
    dc = np.zeros_like(c)
    for i, r in enumerate(radii):
        inner, din = _state(k, r, n, index[i], electric)
        outer, dout = _state(k, r, n, index[i + 1], electric)
        next_c = np.linalg.solve(outer, inner @ c)
        rhs = inner @ dc
        if i == moving:
            rhs += din @ c - dout @ next_c
        c, dc = next_c, np.linalg.solve(outer, rhs)
    # In air A j + B y = (A-jB) (j - a h^(2)).
    a, b = c[:, :, 0].T
    da, db = dc[:, :, 0].T
    scale = a - 1j * b
    return -1j * b / scale, -1j * (a * db - b * da) / scale**2


def sphere(k=K, radii=RADII, eps=EPS, *, moving=1, order=16):
    """Independent exact-series target for normal incidence on concentric shells."""
    if len(eps) != len(radii) or not 0 <= moving < len(eps):
        raise ValueError("expected one permittivity per layer and an interface index")
    if k <= 0 or order < 1 or not np.all(np.diff((0, *radii)) > 0):
        raise ValueError("expected k > 0, positive order and increasing positive radii")
    if np.any(np.imag(eps) > 0) or np.any(np.real(eps) <= 0):
        raise ValueError("expected passive dielectrics with positive real permittivity")
    n = np.arange(1, order + 1)
    a, da = coefficients(k, radii, eps, n, moving, True)
    b, db = coefficients(k, radii, eps, n, moving, False)
    weights = 2 * (2 * n + 1) / (k * radii[-1]) ** 2
    ext = weights @ np.real(a + b)
    scatter = weights @ (abs(a) ** 2 + abs(b) ** 2)
    back = (1j / (2 * k)) * (2 * n + 1) * (-1) ** n
    return Response(ext, ext - scatter, scatter, back @ (a - b), back @ (da - db))
