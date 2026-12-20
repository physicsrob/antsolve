"""Finite conductivity on a round tube with deep skin effect.

Use as a series term in the electric field equation. The same matrix
gives heat as 0.5 * real(i.conj() @ Z @ i) for peak phasors. See
experiments/assembly/loss for the diffusion model and its limitations.
"""

from math import isfinite, pi, sqrt

import numpy as np

from . import mesh
from .round import RoundTube, triplets
from .types import ETA, K_PER_HZ


def _ratio_coefficients():
    # Q = I_0(z)/I_1(z) satisfies Q' = 1 - Q^2 + Q/z.
    c = [1.0]
    for n in range(1, 17):
        c.append((n * c[-1] - sum(c[i] * c[n - i] for i in range(1, n))) / 2)
    return tuple(c)


_RATIO = _ratio_coefficients()
_MU0 = 4e-7 * pi


def impedances(tube: RoundTube, k: float, conductivity: float) -> np.ndarray:
    """Axial impedance in ohms for each harmonic 0 to m, conductivity in S/m.

    For an infinitely long solid cylinder in the transverse quasistatic
    limit, the equivalent surface current is the jump between the magnetic
    fields of the conductor and the air replacing it. Subtracting the air
    logarithmic derivative n leaves z I_(n+1)/I_n. Here z=(1+j)a/delta.

    Assume nonmagnetic metal many skin depths thick. Local variation along
    the conductor must be slow over a skin depth. Wall thickness, open rims
    and the accuracy of the angular resolution require separate checks.
    """
    if not isinstance(tube, RoundTube):
        raise TypeError("finite conductivity requires a round tube")
    wave = mesh.coordinates(k, name="wavenumber")
    sigma = mesh.coordinates(conductivity, name="conductivity")
    if wave.ndim or wave <= 0 or sigma.ndim or sigma <= 0:
        raise ValueError("wavenumber and conductivity must be positive scalars")
    wave, sigma = wave.item(), sigma.item()
    if wave * tube.a > 0.2:
        raise ValueError("round conductor loss requires wavenumber times radius <= 0.2")
    if sigma < (1e4 / ETA) * wave:
        raise ValueError("conductivity must dominate displacement current in the metal")
    inv = sqrt((pi * _MU0 / K_PER_HZ) * wave * sigma)
    ratio = tube.a * inv
    if not isfinite(ratio) or ratio < 20:
        raise ValueError("round conductor radius must span at least 20 skin depths")
    if (tube.a + 20 / inv) * np.max(np.linalg.norm(tube.curvature, axis=1)) > 1:
        raise ValueError("inside bend radius must span at least 20 skin depths")

    # The large-argument expansion is used only for |z| >= 20 sqrt(2).
    # Advance orders by I_n - I_(n+2) = 2(n+1) I_(n+1) / z.
    iz = (0.5 - 0.5j) / ratio
    q = 0j
    for c in reversed(_RATIO):
        q = c + iz * q
    result = np.empty(tube.m + 1, dtype=np.complex128)
    for n in range(tube.m + 1):
        if n:
            q = 1 / (q - 2 * n * iz)
        result[n] = ((1 + 1j) * (inv / sigma)) * q
    if not np.isfinite(result).all() or result[0].real <= 0 or np.any(result.real < result[0].real):
        raise ArithmeticError("invalid round conductor impedance")
    return result


def _angular(m, bend):
    """Fourier Grams for h = 1 - a kappa dot r and its reciprocal."""
    p = 2 * m + 1
    if not bend:
        gram = np.diag(np.r_[1.0, np.full(p - 1, 0.5)])
        return gram, gram
    # Columns expand 1, cos, sin, ... in exp(j n phi) for -m <= n <= m.
    expansion = np.zeros((p, p), complex)
    expansion[m, 0] = 1
    n = np.arange(1, m + 1)
    expansion[m + n, 2 * n - 1] = expansion[m - n, 2 * n - 1] = 0.5
    expansion[m + n, 2 * n] = -0.5j
    expansion[m - n, 2 * n] = 0.5j
    d = np.arange(p) - np.arange(p)[:, None]

    def gram(moments):
        positive = moments[abs(d)]
        weight = np.where(d < 0, positive.conj(), positive)
        return (expansion.conj().T @ weight @ expansion).real

    # Moments <exp(j n phi)/h> follow from the Poisson kernel.
    s = sqrt(1 - abs(bend) ** 2)
    direct = np.zeros(p, complex)
    direct[0] = 1
    if m:
        direct[1] = -bend / 2
    inverse = (bend / (1 + s)) ** np.arange(p) / s
    return gram(direct), gram(inverse)


def _panel(impedance, bend):
    """Integrate in angle and unit panel fraction, factoring out length/(2 pi a)."""
    m = len(impedance) - 1
    p = 2 * m + 1
    axial, hoop = _angular(m, bend)
    # The scalar mean impedance sees the full metric. Carry the excess
    # axial impedance of each nonuniform mode across a bend in the local
    # straight-cylinder approximation. Both real forms are nonnegative.
    axial = impedance[0] * axial
    axial[np.diag_indices(p)] += np.r_[0, np.repeat(impedance[1:] - impedance[0], 2)] / 2
    local = np.zeros((3 * p + 1, 3 * p + 1), complex)
    local[: 2 * p, : 2 * p] = np.kron([[1 / 3, 1 / 6], [1 / 6, 1 / 3]], axial)
    local[2 * p : -1, 2 * p : -1] = impedance[0] * hoop
    # For uniform circulation on a straight cylinder E_phi varies as
    # I_1(z r/a) in metal and r in air, giving the same excess as n=1.
    # Nonuniform hoop currents retain the local scalar approximation.
    if m:
        local[2 * p, 2 * p] += impedance[1] - impedance[0]
    # Products of 4u(1-u) with each endpoint hat and itself.
    local[-1, : 2 * p] = local[: 2 * p, -1] = np.tile(axial[0] / 3, 2)
    local[-1, -1] = impedance[0] * (8 / 15)
    return local


def matrix(tube: RoundTube, k: float, conductivity: float) -> np.ndarray:
    """Complex symmetric addition to a validated round-tube operator, in ohms.

    The solver checks the dense memory budget before calling. Project one
    panel at a time so scratch storage grows linearly with the mesh.
    """
    impedance = impedances(tube, k, conductivity)
    row, col, value = triplets(tube, k)[0]
    stride = 3 * (2 * tube.m + 1) + 1
    index = np.argsort(row)
    cuts = np.searchsorted(row[index], stride * np.arange(tube.panels + 1))
    result = np.zeros((tube.n, tube.n), complex)
    with np.errstate(over="raise", invalid="raise"):
        for i, length in enumerate(tube.length):
            if i == 0 or tube.section[i] != tube.section[i - 1]:
                local = _panel(impedance, tube.a * complex(*tube.curvature[i]))
            entries = index[cuts[i] : cuts[i + 1]]
            labels, inverse = np.unique(col[entries], return_inverse=True)
            lift = np.zeros((stride, len(labels)))
            lift[row[entries] - stride * i, inverse] = value[entries]
            block = lift.T @ local @ lift
            result[np.ix_(labels, labels)] += (block + block.T) * (length / (4 * pi * tube.a))
    return result
