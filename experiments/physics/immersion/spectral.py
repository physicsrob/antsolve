"""Extend the vacuum spectral cylinder control to passive complex wavenumber."""

from functools import lru_cache
from math import pi

import numpy as np
import torch
from scipy import special

from ...galerkin.reference import excitation, odd_bessels, orders
from .cylinder import Current, MU0, Tube


@lru_cache(maxsize=2)
def _tail(modes, cutoff):
    """Frequency-independent quadrature over the evanescent tail."""
    x, w = special.roots_legendre(16)
    q = (np.arange(12, cutoff, 8)[:, None] + 4 * x).ravel()
    return q, np.tile(4 * w, len(q) // len(x)), odd_bessels(modes, q)


def spectral(host, modes, tube=Tube(), cutoff=4096):
    """Global rim modes and a Bessel transform, using a scalar host."""
    length = tube.length / 2
    rho = tube.radius / length
    k = host.k.item()
    kappa = k * length
    edge = kappa.real
    if not 0 < edge < 8 or cutoff % 8 or cutoff < 8:
        raise ValueError("expected beta * half length below 8 and cutoff a multiple of 8")
    n = orders(modes)
    # Cluster on both sides of the lossless branch. In lossy media the
    # branch point moves off this real integration path.
    x, w = special.roots_legendre(40)
    t = (1 + x) / 2
    q = np.r_[edge * (1 - t**4), edge + (8 - edge) * t**4]
    w = 2 * w * t**3
    w = np.r_[edge * w, (8 - edge) * w]
    matrix = np.diag(-1 / (8 * pi * rho * n)).astype(complex)
    for q, w, bessel in [
        (q, w, special.jv(n[:, None], q)),
        _tail(modes, cutoff),
    ]:
        # The outgoing root has positive imaginary part at zero loss.
        s = rho * np.sqrt(q**2 - kappa**2 + 0j)
        green = special.iv(0, s) * special.kv(0, s) / (2 * pi)
        remainder = (kappa**2 / q**2 - 1) * green + 1 / (4 * pi * rho * q)
        matrix += (bessel * (w * remainder)) @ bessel.T
    matrix *= 1j * host.omega * MU0 / k * pi / kappa * n[:, None] * n
    b = excitation(modes, fraction=tube.span / tube.length)
    coeff = np.linalg.solve(matrix, b)
    # z = L sin(v) removes the square-root singularity of dI/dz at the rims.
    count = 2 * modes + 32
    dv = pi / count
    v = (np.arange(count) + 0.5) * dv - pi / 2
    phase = np.outer(v, n)
    current = (np.cos(phase) @ coeff) * (length * np.cos(v) * dv)
    derivative = -(np.sin(phase) @ (n * coeff)) * dv
    data = (b @ coeff, length * np.sin(v), current, derivative)
    return Current(host, tube, *(torch.as_tensor(a) for a in data))
