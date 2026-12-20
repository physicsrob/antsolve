"""Full circular tube coupled by the reciprocal weak EFIE to a separate thin sheet."""

from dataclasses import dataclass

import numpy as np
from scipy import linalg, special

from . import sheet, tube
from .tube import AXIS, CENTER, ETA, K, L

RAY = np.array((2, -1, 2)) / 3
P = np.array((-4, 2, 5)) / (3 * np.sqrt(5))
Q = np.array((1, 2, 0)) / np.sqrt(5)
GAP = 0.035


def mutual(n, m, y, z, gap, *, axial, around, order, axis=AXIS, center=CENTER):
    """Tube-by-sheet mutual impedance. Both divergence and current are tested."""
    if axial <= n or around <= 2 * (m + 1):
        raise ValueError("increase tube quadrature")
    points, tangent, theta, phi = tube.grid(axial, around, axis, center)
    u, b = tube.axial_basis(n, theta)
    zhat, yhat, dz, dy = sheet.potentials(points, gap, y, z, order)
    block = np.empty(((2 * m + 1) * (2 * n + 1), zhat.shape[-1] + yhat.shape[-1]), complex)
    for a, (f, h) in enumerate(tube.azimuthal_basis(m, phi)):
        first = a * (2 * n + 1)
        for component, vector, charge, cols in (
            (2, zhat, dz, slice(zhat.shape[-1])),
            (1, yhat, dy, slice(zhat.shape[-1], None)),
        ):
            weighted = b @ (f @ charge)
            block[first : first + n, cols] = (
                K**2 * axis[component] * (u @ (f @ vector)) + weighted[1:]
            )
            hoop = K**2 * (b @ ((h * tangent[:, component]) @ vector))
            block[first + n : first + 2 * n + 1, cols] = hoop + weighted if a else hoop
    return block / around


def tube_moment(current, ray, n, m, axis=AXIS, center=CENTER):
    """Integrate the actual surface currents in spatial coordinates."""
    points, tangent, theta, phi = tube.grid(n + 32, 2 * m + 16, axis, center)
    u, b = tube.axial_basis(n, theta)
    coeff = current.reshape(-1, 2 * n + 1)
    f, h = (np.stack(v) for v in zip(*tube.azimuthal_basis(m, phi)))
    axial = (coeff[:, :n] @ u).T @ f
    hoop = (coeff[:, n:] @ b).T @ h
    weights = axial[:, :, None] * axis + hoop[:, :, None] * tangent
    phase = np.exp(1j * K * (ray @ points.reshape(-1, 3).T))
    return phase @ weights.reshape(-1, 3) / len(phi)


def directions(polar):
    z, w = special.roots_legendre(polar)
    phi = np.arange(2 * polar) * np.pi / polar
    r = np.sqrt(1 - z**2)
    x, y = (np.outer(r, f(phi)).ravel() for f in (np.cos, np.sin))
    return np.column_stack((x, y, np.repeat(z, len(phi)))), np.repeat(w * np.pi / polar, len(phi))


@dataclass
class Solution:
    z: complex
    n: int
    m: int
    wire: np.ndarray
    sheet_currents: list
    gap: float
    axis: np.ndarray
    center: np.ndarray

    def field(self, ray):
        moment = tube_moment(self.wire, ray, self.n, self.m, self.axis, self.center)
        sheet_phase = np.exp(-1j * K * self.gap / L * ray[:, :1])
        moment += sheet_phase * sum(s.moment(ray, j) for s, j in self.sheet_currents)
        transverse = moment - (moment * ray).sum(axis=1, keepdims=True) * ray
        return -1j * ETA * K / (4 * np.pi) * transverse

    def observe(self):
        f = self.field(RAY[None, :])[0]
        return np.array([self.z, f @ P, f @ Q])

    def power(self, polar=12):
        ray, w = directions(polar)
        return (1 / self.z).real / 2, w @ (abs(self.field(ray)) ** 2).sum(1) / (2 * ETA)


class Model:
    def __init__(self, y, z, n, m, *, order=12, axis=AXIS, center=CENTER):
        self.y, self.z = y, z
        self.n, self.m = n, m
        self.axis, self.center = axis, center
        self.wire, self.drive = tube.equation(n, m)
        self.sectors = [(s, linalg.lu_factor(s.matrix(order))) for s in sheet.sections(y, z)]

    def solve(self, gap, *, controls=None, coupling=None, **quadrature):
        """Eliminate all four plate sectors before restricting the tube basis."""
        c = (
            coupling
            if coupling is not None
            else mutual(
                self.n,
                self.m,
                self.y,
                self.z,
                gap,
                axis=self.axis,
                center=self.center,
                **quadrature,
            )
        )
        a = self.wire.copy()
        maps = []
        for sector, factor in self.sectors:
            cross = c @ sector.projection
            induced = linalg.lu_solve(factor, -cross.T)
            a += cross @ induced
            maps.append((sector, induced))
        results = {}
        for case, (n, m) in (controls or {"prediction": (self.n, self.m)}).items():
            if not (2 <= n <= self.n and 0 <= m <= self.m):
                raise ValueError("basis larger than assembly")
            indices = np.arange(2 * m + 1)[:, None] * (2 * self.n + 1)
            indices = (indices + np.r_[0:n, self.n : self.n + n + 1]).ravel()
            rhs = self.drive[indices]
            sub = a[np.ix_(indices, indices)]
            scale = 1 / np.sqrt(abs(sub).max(axis=1))
            coeff = scale * linalg.solve(scale[:, None] * sub * scale, scale * rhs, assume_a="sym")
            full = np.zeros(len(a), complex)
            full[indices] = coeff
            currents = [(s, f @ full) for s, f in maps]
            results[case] = Solution(
                1 / (rhs @ coeff), n, m, coeff, currents, gap, self.axis, self.center
            )
        return results
