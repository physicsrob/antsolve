"""Current-driven solutions and power observations at the three source radii."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.special import j0, j1, roots_legendre

from .geometry import EPSILON, ETA, GAP, K, RADII, linear, quadratic
from .operators import gauss, surface, volume


def hermitian(a):
    return 0.5 * (a + a.conj().T)


@dataclass
class Result:
    impedance: np.ndarray
    currents: np.ndarray
    radiated: np.ndarray
    absorbed: np.ndarray
    flux: np.ndarray
    reverse: float
    residual: float

    @property
    def accepted(self):
        return hermitian(self.impedance) / 2

    @property
    def balance(self):
        return np.linalg.norm(self.accepted - self.radiated - self.absorbed) / np.linalg.norm(
            self.accepted
        )


def _solve(g, exterior, interior=None):
    n = len(RADII)
    z = exterior if interior is None else exterior + interior
    count = g.metal_count if interior is None else g.unknowns
    A, B = z[:count, :count], z[:count, -n:]
    # All source distributions share one factorization. Balance row and
    # column scales for both weakly radiating and highly reactive modes.
    scale = 1 / np.sqrt(np.abs(A.diagonal()))
    solution = np.linalg.solve(A * scale[:, None] * scale, -B * scale[:, None]) * scale[:, None]
    currents = np.zeros((g.size, n), dtype=complex)
    currents[:count] = solution
    currents[-n:] = np.eye(n)
    Z = z[-n:] @ currents
    heat = (
        np.zeros_like(Z)
        if interior is None
        else hermitian(currents.conj().T @ interior @ currents) / 2
    )
    rad, flux = power(g, currents)
    reverse = np.linalg.norm(Z - Z.T) / np.linalg.norm(Z)
    residual = np.linalg.norm(A @ solution + B) / np.linalg.norm(B)
    return Result(Z, currents, rad, heat, flux, reverse, residual)


def experiment(g, transparent=False):
    exterior = surface(g) + volume(g)
    air = _solve(g, exterior)
    loaded = _solve(g, exterior, surface(g, EPSILON))
    ghost = _solve(g, exterior, surface(g, 1)) if transparent else None
    return exterior[-len(RADII) :, -len(RADII) :], air, loaded, ghost


def sampled(g, currents, order):
    """Test-independent angular moments. Coordinates and currents use mm and A."""
    u, w = gauss(order)
    p = g.points(np.arange(g.count), u)
    n = currents.shape[1]

    def apply(matrix, shape):
        coeff = (matrix @ currents).reshape(g.count, -1, n)
        return (shape[None] @ coeff) * w[None, :, None]

    J = apply(g.J, quadratic(u))
    M = apply(g.M, linear(u))
    D = apply(g.D, linear(u))
    return p, J, M, D, w


def power(g, currents):
    """Radiation and inward surface flux quadratic forms in W for peak currents."""
    p, J, M, _, w = sampled(g, currents, 10)
    # For the oriented collar n=phi cross tangent. Physical fields there
    # are H_phi=J_t and E_t=eta M_phi. Undo both quadrature weights once.
    flux = np.einsum("pua,pub,pu->ab", J.conj(), M, 1 / (p[:, :, 0] * g.length[:, None] * w))
    flux = ETA / (4 * pi) * hermitian(flux)

    mu, wt = roots_legendre(24)
    st = np.sqrt(1 - mu**2)[:, None]
    rho, z = p.reshape(-1, 2).T
    phase = np.exp(1j * K * mu[:, None] * z)
    b0, b1 = j0(K * st * rho), 1j * j1(K * st * rho)
    n = currents.shape[1]
    jr, jz = ((J * g.tangent[:, axis, None, None]).reshape(-1, n) for axis in range(2))
    electric = mu[:, None] * ((phase * b1) @ jr) - st * ((phase * b0) @ jz)
    magnetic = (phase * b1) @ M.reshape(-1, n)
    x = K * st * RADII
    volume_wave = -GAP * st * np.sinc(K * mu[:, None] * GAP / (2 * pi)) * (2 * j1(x) / x)
    F = -1j * ETA * K / (4 * pi) * (electric + magnetic + volume_wave)
    return pi / ETA * (F.conj().T @ (wt[:, None] * F)), flux
