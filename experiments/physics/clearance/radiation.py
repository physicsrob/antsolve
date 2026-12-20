"""Radiated power through independent spatial Fourier integrals."""

import numpy as np
from scipy import special

from ...galerkin import reference
from .plate import K, L


def samples(axis, order):
    """Gauss positions and weighted values of mirrored pulses and hats."""
    knots, n = axis.positive, axis.n
    s, w = special.roots_legendre(order)
    s, w = (s + 1) / 2, w / 2
    x = knots[:-1, None] + np.diff(knots)[:, None] * s
    p = np.eye(n)[:, None, :] * w[None, :, None]
    h = p * (1 - s)[None, :, None] + np.eye(n, k=1)[:, None, :] * (s * w)[None, :, None]
    h = h[:, :, int(axis.odd_hat) :] * np.diff(knots)[:, None, None]
    sign = -1 if axis.odd_hat else 1
    return (
        np.r_[x, -x].ravel(),
        np.vstack((p, -sign * p)).reshape(2 * n * order, -1),
        np.vstack((h, sign * h)).reshape(2 * n * order, -1),
    )


def moment(sheet, n, m, gap, coefficients, direction, order=6):
    """Sum the tube and finite plate contributions with their relative phase."""
    nx, ny, nz = direction.T
    stop = (2 * m + 1) * n
    tube = coefficients[:stop].reshape(-1, n)
    axial = tube[: m + 1]
    delta = tube[m + 1 :] - axial[1:]
    jz = coefficients[stop : stop + sheet.y.n * sheet.z.n].reshape(sheet.y.n, -1)
    jy = coefficients[stop + jz.size :].reshape(sheet.y.n - 1, sheet.z.n)
    count = 2 * n + 32
    theta = np.pi * ((np.arange(count) + 0.5) / count - 0.5)
    phase = np.exp(1j * K * np.outer(nz, np.sin(theta))) * (np.pi / count)
    mode = np.outer(reference.orders(n), theta)
    az = phase @ (np.cos(theta)[:, None] * np.cos(mode.T)) @ (axial / reference.orders(n)).T
    ah = -phase @ np.sin(mode.T) @ delta.T
    ah *= reference.RHO / np.arange(1, m + 1)
    phi = np.arange(2 * m + 20) * np.pi / (m + 10)
    x, y = np.cos(phi), np.sin(phi)
    ring = np.exp(1j * K * reference.RHO * (np.outer(nx, x) + np.outer(ny, y))) / len(phi)
    tube_z = ring * (az @ np.cos(np.outer(np.arange(m + 1), phi)))
    tube_h = ring * (ah @ np.sin(np.outer(np.arange(1, m + 1), phi)))

    def transform(axis, u):
        coord, p, h = samples(axis, order)
        phase = np.exp(1j * K * np.outer(u, coord))
        return phase @ p, phase @ h

    py, hy = transform(sheet.y, ny)
    pz, hz = transform(sheet.z, nz)
    offset = np.exp(-1j * K * nx * gap / L)
    plate_z = offset * ((py @ jz) * hz).sum(1)
    plate_y = offset * ((hy @ jy) * pz).sum(1)
    return np.column_stack((-tube_h @ y, tube_h @ x + plate_y, tube_z.sum(1) + plate_z))


def power(sheet, n, m, gap, solution, polar=12):
    u, weight = special.roots_legendre(polar)
    v = np.arange(2 * polar) * np.pi / polar
    x, y = np.outer(np.sqrt(1 - u * u), np.cos(v)), np.outer(np.sqrt(1 - u * u), np.sin(v))
    ray = np.column_stack((x.ravel(), y.ravel(), np.repeat(u, len(v))))
    total = moment(sheet, n, m, gap, solution.coefficients, ray)
    field = total - (total * ray).sum(1)[:, None] * ray
    integrated = np.repeat(weight * np.pi / polar, len(v)) @ (abs(field) ** 2).sum(1)
    return integrated * reference.ETA / 2 * (K / (4 * np.pi)) ** 2
