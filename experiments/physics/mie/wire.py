"""Open tube beside the inscribed sphere. Only the tube uses a current basis."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy import special

from ...galerkin import reference as ref
from .sphere import _coefficients, _features

L = ref.HALF_LENGTH_M
ETA = ref.ETA
KAPPA = ref.electrical_length(299792458)
K = KAPPA / L
RADIUS = 0.04
CENTER = np.array((-.075, .025, .155))


def _even_orders(modes, cutoff):
    """Odd-in-z currents use J_2, J_4, ... in the reference spectral integral."""
    n = 2 * np.arange(1, modes + 1)
    node, weight = special.roots_legendre(ref.BRANCH_ORDER)
    u = (1 + node) / 2
    lo = KAPPA * (1 - u**4)
    hi = KAPPA + (8 - KAPPA) * u**4
    q = np.concatenate((lo, hi))
    w = 2 * weight * u**3
    w = np.concatenate((KAPPA * w, (8 - KAPPA) * w))
    x = ref.RHO * np.sqrt(KAPPA**2 - lo**2)
    green = np.concatenate((-.25j * special.j0(x) * special.hankel2(0, x),
                            ref._evanescent(KAPPA, hi)))
    b = special.jv(n[:, None], q)
    matrix = (b * (w * ref._remainder(KAPPA, q, green))) @ b.T
    node, weight = special.roots_legendre(ref.PANEL_ORDER)
    for start in range(8, cutoff, 2048):
        mid = np.arange(start + 4, min(start + 2048, cutoff), 8)
        q = (mid[:, None] + 4 * node).ravel()
        w = np.tile(4 * weight, len(mid))
        odd = ref.odd_bessels(modes + 1, q)
        b = q * (odd[:-1] + odd[1:]) / (2 * n[:, None])
        r = ref._remainder(KAPPA, q, ref._evanescent(KAPPA, q))
        matrix += (b * (w * r)) @ b.T
    matrix[np.diag_indices(modes)] -= 1 / (8 * pi * ref.RHO * n)
    return 1j * ETA * pi / KAPPA * n[:, None] * n * matrix


def bare(modes=64, cutoff=8192):
    """Vacuum operator for modes even plus modes odd functions in z."""
    high = ref.high_integral(KAPPA, modes, cutoff, ref.PANEL_ORDER)
    w = np.zeros((2 * modes, 2 * modes), complex)
    w[::2, ::2] = ref.operator(KAPPA, high, ref.BRANCH_ORDER)
    w[1::2, 1::2] = _even_orders(modes, cutoff)
    return w


def tube_grid(modes, axial, ring, center=CENTER):
    """Midpoint quadrature in polar angle and uniform ring average."""
    if axial <= 2 * modes:
        raise ValueError("use more axial nodes than current functions")
    theta = (np.arange(axial) + 0.5) * (pi / axial)
    phi = np.arange(ring) * (2 * pi / ring)
    radius = L * ref.RHO if ring > 1 else 0.0
    p = np.empty((axial, ring, 3))
    p[:, :, 0] = radius * np.cos(phi)
    p[:, :, 1] = radius * np.sin(phi)
    p[:, :, 2] = L * np.cos(theta[:, None])
    n = np.arange(1, 2 * modes + 1)
    basis = (-1)**((n - 1) // 2)[:, None] * np.sin(n[:, None] * theta)
    weights = L * (pi / axial) * np.sin(theta)
    return p.reshape((-1, 3)) - center, basis * weights


def project(modes=64, axial=256, ring=8, order=24, center=CENTER):
    """Integrate all wave amplitudes over each axial test current."""
    points, axial_weights = tube_grid(modes, axial, ring, center)
    direction = np.broadcast_to([0., 0., 1.], points.shape)

    def integrate(field):
        return axial_weights @ field.reshape((axial, ring, -1)).mean(axis=1)

    return [tuple(map(integrate, pair))
            for pair in _features(K, RADIUS, points, direction, order, ETA)]


def correction(features, epsilon_r, size):
    """Return reciprocal material correction and its analytic εr derivative."""
    coef, dcoef = _coefficients(K * RADIUS, epsilon_r, len(features))
    z = np.zeros((size, size), complex)
    dz = np.zeros_like(z)
    for n, pair in enumerate(features):
        for i, field in enumerate(pair):
            term = field[:size] @ field[:size].T
            z += coef[i, n] * term
            dz += dcoef[i, n] * term
    scale = 1j * ETA * K**2 / (4 * pi)
    return scale * z, scale * dz


@dataclass
class Feed:
    bare: complex
    shift: complex
    frozen: complex
    derivative: complex
    current: np.ndarray


def solve(matrix, features, epsilon_r):
    """Loaded reaction, holding the port shape fixed throughout."""
    size = len(matrix)
    b = np.zeros(size)
    b[::2] = ref.excitation(size // 2)
    z, dz = correction(features, epsilon_r, size)
    c0 = np.linalg.solve(matrix, b)
    c = np.linalg.solve(matrix + z, b)
    bare_z = 1 / (b @ c0)
    loaded_z = 1 / (b @ c)
    # Normalize to 1 A peak feed current for reaction and power calculations.
    c0 *= bare_z
    c *= loaded_z
    return Feed(bare_z, loaded_z - bare_z, c0 @ z @ c0, c @ dz @ c, c)


def farfield(unit, current, center=CENTER):
    """Cartesian vector before transverse projection, referred to sphere center."""
    mu = unit[:, 2]
    q = KAPPA * mu
    n = np.arange(1, len(current) + 1)[:, None]
    nonzero = q != 0
    axial = np.full(len(q), pi / 2 * current[0], complex)
    kernel = pi * n * special.jv(n, q[nonzero]) / q[nonzero]
    axial[nonzero] = current @ (np.where(n % 2 == 1, 1, 1j) * kernel)
    ring = special.j0(KAPPA * ref.RHO * np.sqrt(1 - mu**2))
    phase = np.exp(-1j * K * (unit @ center))
    field = np.zeros(unit.shape, complex)
    field[:, 2] = -1j * ETA * KAPPA / (4 * pi) * phase * axial * ring
    return field
