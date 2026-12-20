"""Reciprocal round-tube / rectangular-sheet coupling at positive clearance."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import linalg

from ...galerkin import reference
from ..coupled import pair
from .plate import FACTOR, K, L, Axis, Plate, contour

RHO = reference.RHO


def grid(ny=16, nz=16, *, focus=True):
    def knots(n):
        if n % 2:
            raise ValueError("use even mesh counts")
        return np.sin(np.pi / 2 * np.linspace(0, 1, n // 2 + 1))

    return Plate(Axis(knots(ny) ** (2 if focus else 1), True), Axis(knots(nz), False))


@lru_cache(maxsize=2)
def tube(n, m, rule=pair.Rule()):
    """Average opposite and equal drives to isolate the single-tube self block."""
    case = pair.Pair(15, 2 * L, RHO * L, 299792458)
    a = sum(pair.moments(case, n, m, s, rule=rule).matrix() for s in (-1, 1)) / 2
    v = np.zeros(len(a))
    v[:n] = reference.excitation(n) / reference.orders(n)
    return a, v


@dataclass(frozen=True)
class Coupling:
    mutual: np.ndarray
    vector_slope: np.ndarray
    charge_slope: np.ndarray


def coupling(sheet, n, m, gap, *, order, axial=512, around=16):
    """Return C and its spacing derivative with both pieces of metal fixed in shape."""
    if gap <= L * RHO or around <= 2 * (m + 1) or axial <= n:
        raise ValueError("check the clearance or quadrature settings")
    # z/L = sin(theta) removes inverse-square-root singularities at tube ends.
    theta = np.pi * ((np.arange(axial) + 0.5) / axial - 0.5)
    modes = reference.orders(n)[:, None]
    rise = np.cos(modes * theta) * (np.pi / axial * np.cos(theta)) / modes
    slope = -np.sin(modes * theta) * (np.pi / axial)
    phi = 2 * np.pi * np.arange(around) / around
    harmonics = np.arange(m + 1)[:, None]
    cosine = np.cos(harmonics * phi) / around
    sine = np.sin(harmonics[1:] * phi) * np.cos(phi) / around
    sine *= RHO / harmonics[1:]
    dx = gap / L + RHO * np.cos(phi)
    t, w = contour(order, 7 / (gap / L - RHO), tail=False)
    rings, loops, vz, dz = [], [], [], []
    for ti, wi in zip(t, w):
        p, h = sheet.y.potential(ti, RHO * np.sin(phi))
        g = FACTOR * wi * np.exp(-((ti * dx) ** 2))
        s = np.stack((g, g * (-2 * ti**2 / L) * dx))
        rings.append((s[:, None, :] * cosine) @ p)
        loops.append((s[:, None, :] * sine) @ h)
        p, h = sheet.z.potential(ti, np.sin(theta))
        vz.append(rise @ h)
        dz.append(slope @ p)

    def product(a, b):
        nt, _, r, ny = a.shape
        nz = sheet.z.n
        block = a.transpose(1, 2, 3, 0).reshape(2 * r * ny, nt) @ np.reshape(b, (nt, n * nz))
        return block.reshape(2, r, ny, n, nz).transpose(0, 1, 3, 2, 4).reshape(2, r * n, ny * nz)

    # First index selects either the interaction itself or its derivative.
    rings = np.asarray(rings)
    d = sheet.divergence
    vector = np.zeros((2, (2 * m + 1) * n, d.shape[1]), complex)
    scalar = np.zeros_like(vector)
    stop = (m + 1) * n
    split = sheet.z.n * sheet.y.n
    vector[:, :stop, :split] = K**2 * product(rings, vz)
    hoop = K**2 * product(np.asarray(loops), dz)
    vector[:, n:stop, split:] = -hoop
    vector[:, stop:, split:] = hoop
    charge = (-product(rings, dz).reshape(2 * stop, -1) @ d).reshape(2, stop, -1)
    scalar[:, :n] = charge[:, :n]
    scalar[:, stop:] = charge[:, n:]
    return Coupling(vector[0] + scalar[0], vector[1], scalar[1])


@dataclass(frozen=True)
class Result:
    z: complex
    vector: complex
    charge: complex
    residual: float
    coefficients: np.ndarray

    @property
    def slope(self):
        return self.vector + self.charge


def solve(tube_system, sheet_matrix, c):
    tube_matrix, drive = tube_system
    nt = len(drive)
    a = np.block([[tube_matrix, c.mutual], [c.mutual.T, sheet_matrix]])
    v = np.pad(drive, (0, len(sheet_matrix)))
    scale = 1 / np.sqrt(abs(a).max(axis=1))
    x = scale * linalg.solve(scale[:, None] * a * scale, scale * v, assume_a="sym")
    residual = np.linalg.norm(a @ x - v) / np.linalg.norm(v)
    z = 1 / (v @ x)
    parts = [2 * z**2 * (x[:nt] @ b @ x[nt:]) for b in (c.vector_slope, c.charge_slope)]
    return Result(z, *parts, residual, x)


def run(sheet, n=32, m=1, gap=0.015, order=12, **kwargs):
    return solve(tube(n, m), sheet.matrix(order), coupling(sheet, n, m, gap, order=order, **kwargs))
