"""Outgoing modal boundary of a semi-infinite lossless coax, z < 0."""

from dataclasses import dataclass
from math import isfinite, log, pi, sqrt

import numpy as np
import torch

from .._conventions import ETA


def _assemble(elements):
    """Assemble adjacent radial elements, retaining both wall nodes."""
    n, m, _ = elements.shape
    axes = np.arange(n)[:, None] * (m - 1) + np.arange(m)
    matrix = np.zeros((n * (m - 1) + 1,) * 2)
    np.add.at(matrix, (axes[:, :, None], axes[:, None, :]), elements.real)
    return matrix


@dataclass(frozen=True)
class Aperture:
    impedance: float
    beta: float
    cutoff: float
    operator: torch.Tensor
    drive: torch.Tensor
    average: torch.Tensor

    def terminal(self, q, distance):
        """TEM voltage reflection, current and aperture drive for 1 V total."""
        phase = self.beta * distance
        if not isfinite(phase):
            raise ValueError("unresolved reference distance")
        # The field solve has 1 V incident at z=0. At z=-distance
        # the incident and reflected voltages pick up opposite phases.
        advance = complex(np.exp(-1j * phase))
        current = self.average @ q
        reflection = (1 - self.impedance * current) * advance**2
        if 1 + reflection == 0:
            raise ArithmeticError("zero TEM voltage at the reference plane")
        scale = advance / (1 + reflection)
        admittance = (1 - reflection) / (self.impedance * (1 + reflection))
        return reflection, admittance, scale


def match(kr, mr, k, feed):
    """Match every discrete axisymmetric line mode to the aperture trace.

    K and M use the same dr/r quadrature as the meridian. The constant
    TEM mode is exact. Whiten the mass matrix, then remove this mode by
    QR before diagonalizing the positive Neumann problem. With exp(+jwt),
    outgoing Q varies as exp(+j beta z) or exp(+alpha z) into z < 0.
    """
    beta = k * sqrt(feed.epsilon_r)
    depth = log(feed.wall_radius / feed.pin_radius)
    impedance = ETA * depth / (2 * pi * sqrt(feed.epsilon_r))
    stiffness, mass = _assemble(kr), _assemble(mr)
    weight = mass.sum(axis=1)
    norm = weight.sum()
    if not abs(norm / depth - 1) < 1e-8:
        raise ArithmeticError("under-resolved coax radial quadrature")
    root = np.linalg.cholesky(mass)
    modes, _ = np.linalg.qr(root.sum(axis=0)[:, None], mode="complete")
    basis = np.linalg.solve(root.T, modes[:, 1:])
    chi2, vectors = np.linalg.eigh(basis.T @ stiffness @ basis)
    if not chi2[0] > 0:
        raise ArithmeticError("unresolved higher coax modes")
    if not beta < sqrt(chi2[0]):
        raise ValueError("the coax supports a higher propagating axisymmetric mode")
    dual = mass @ basis @ vectors
    decay = np.sqrt(chi2 - beta * beta)
    matrix = (dual * decay) @ dual.T
    # Enforce the exact null mode despite rounding in very short cells.
    matrix[np.diag_indices_from(matrix)] -= matrix.sum(axis=1)
    operator = (matrix + 1j * beta * np.outer(weight, weight) / norm) / feed.epsilon_r
    drive = (2j * beta / (feed.epsilon_r * impedance)) * weight
    return Aperture(
        impedance,
        beta,
        sqrt(chi2[0]),
        torch.from_numpy(operator),
        torch.from_numpy(drive),
        torch.from_numpy((weight / norm).astype(complex)),
    )
