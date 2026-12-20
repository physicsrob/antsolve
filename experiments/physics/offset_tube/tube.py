"""Straight circular open tube with no axial or azimuthal reflection constraints."""

from functools import lru_cache

import numpy as np
from scipy import linalg, special

from ...galerkin import reference
from ..clearance.plate import K, L
from ..coupled import pair

RHO = reference.RHO
ETA = reference.ETA
CENTER = np.array((0, 0.18 / L, 0))
AXIS = np.array((0, 0.6, 0.8))
X = np.array((1, 0, 0))


def grid(count, around, axis=AXIS, center=CENTER):
    """Rings in units of half-length L. Angle zero is along +x."""
    theta = np.pi * ((np.arange(count) + 0.5) / count - 0.5)
    phi = 2 * np.pi * np.arange(around) / around
    b = np.cross(axis, X)
    normal = np.outer(np.cos(phi), X) + np.outer(np.sin(phi), b)
    tangent = np.cross(axis, normal)
    r = center + np.sin(theta)[:, None, None] * axis + RHO * normal
    return r, tangent, theta, phi


def axial_basis(n, theta):
    """Rows of U_n dt and B_n dt, t = sin(theta). Include B_0 dt = dtheta."""
    j = np.arange(1, n + 1)[:, None]
    x = j * theta
    u = np.where(j % 2, np.cos(x), np.sin(x)) / j
    b = np.where(j % 2, -np.sin(x), np.cos(x))
    dtheta = np.pi / len(theta)
    return u * (dtheta * np.cos(theta)), np.vstack((np.ones(len(theta)), b)) * dtheta


def azimuthal_basis(m, phi):
    """Axial and hoop current weights. The hoop tangent is applied separately."""
    yield np.ones_like(phi), RHO * np.ones_like(phi)
    for a in range(1, m + 1):
        c, s = np.cos(a * phi), np.sin(a * phi)
        yield c, RHO / a * s
        yield s, -RHO / a * c


def _integrate(n, m, rule):
    """Use the pair study's axial contour for all orders, including J_0."""
    j = np.arange(n + 1)[:, None]
    a = np.arange(m + 1)
    total = np.zeros((3, m + 1, n + 1, n + 1), complex)

    def add(q, w, h, tail=False):
        beta = RHO * np.emath.sqrt((q - K) * (q + K))
        # Only use the two self kernels. Both are independent of pair spacing.
        scalar, hoop, _, _ = pair.angular(beta, 15, a, a)
        # An azimuthally uniform hoop has twice the positive-order normalization.
        hoop[:, 0] *= 2
        weights = [
            scalar * (K / q[:, None]) ** 2,
            -scalar,
            hoop * (K * RHO / np.maximum(a, 1)) ** 2,
        ]
        for form, kernel in zip(total, weights, strict=True):
            for i in a:
                term = (h * (w * kernel[:, i])) @ h.T
                form[i] += term.real if tail else term

    split = rule.split * (n // 2) + 8
    for q, w in pair._real_nodes(K, split, rule):
        add(q, w, special.jv(j, q))
    x, w = special.roots_legendre(rule.smooth)
    u = (1 + x) / 2
    q = split / u
    h = special.hankel1e(j, q)
    for component in (h.real, h.imag):
        add(q, w * split / (4 * u**2), component)
    x, w = special.roots_laguerre(rule.rotated)
    q = split + 0.5j * x
    add(q, 0.25j * np.exp(2j * split) * w, special.hankel1e(j, q), tail=True)
    total *= (1j * ETA * np.pi / K) * ((j + j.T) % 2 == 0)
    return (total + total.swapaxes(-2, -1)) / 2


@lru_cache(maxsize=4)
def equation(n, m, rule=pair.Rule()):
    """Self impedance and a unit-voltage drive, ordered mean, cos 1, sin 1, ..."""
    if n < 2 or n % 2 or m < 0:
        raise ValueError("use positive even n and nonnegative m")
    blocks = []
    for a, (ax, charge, hoop) in enumerate(_integrate(n, m, rule).transpose(1, 0, 2, 3)):
        block = linalg.block_diag(ax[1:, 1:], hoop)
        block[:n, :n] += charge[1:, 1:]
        if a:
            block[:n, n:] += charge[1:]
            block[n:, :n] += charge[:, 1:]
            block[n:, n:] += charge
        blocks.extend([block] * (2 if a else 1))
    z = linalg.block_diag(*blocks)
    drive = np.zeros(len(z))
    drive[:n:2] = reference.excitation(n // 2) / reference.orders(n // 2)
    return z, drive
