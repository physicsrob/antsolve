"""Independent coherent emission check for the open tube and cube currents."""

import numpy as np
from scipy.special import roots_legendre, j0, spherical_jn

from .model import WIRE, ETA, K, arms
from .surface import DIV, parity


def moments(edge, p, q):
    """Integrate exp(jqx)P_l over each interval, and test two point planes."""
    width = np.diff(edge)
    center = (edge[1:] + edge[:-1]) / 2
    phase = np.exp(1j * q[:, None] * center) * width
    t = q[:, None] * width / 2
    seg = np.stack(
        [phase * (1j * np.sign(t)) ** ell * spherical_jn(ell, np.abs(t)) for ell in range(p + 1)],
        axis=-1,
    )
    return np.column_stack((seg.reshape(len(q), -1), np.exp(1j * q[:, None] * edge[[0, -1]])))


def pattern(problem, result, direction):
    q = K * direction
    data = [moments(edge, problem.p, x) for edge, x in zip(problem.axes, q.T)]
    electric, magnetic = (np.zeros_like(direction, complex) for _ in range(2))
    j = problem.j
    for is_m, basis, coeff, field in (
        (False, j, result["q"][: j.n], electric),
        (True, problem.m, result["q"][j.n :], magnetic),
    ):
        for g in basis.pieces:
            if g.component == DIV:
                continue
            a, b, c = (v[:, idx] for v, idx in zip(data, g.ids))
            b += parity(g.component, is_m, 1) * b.conj()
            c += parity(g.component, is_m, 2) * c.conj()
            values = (g.matrix @ coeff).reshape(a.shape[1], b.shape[1], c.shape[1])
            field[:, g.component] += np.einsum("ia,ib,ic,abc->i", a, b, c, values, optimize=True)
    length = WIRE.half_length_m
    axial = moments(np.array([0.0, length]), arms().shape[0] - 1, q[:, 2])
    wire = 2 * axial[:, :-2].real @ (arms() @ result["current"])
    electric[:, 2] += wire * j0(WIRE.radius_m * np.linalg.norm(q[:, :2], axis=1))
    return (
        electric
        - direction * (electric * direction).sum(1)[:, None]
        - np.cross(direction, magnetic)
    )


def power(problem, result, order=18):
    """Integrate a full sphere. Port power uses 1 V peak."""
    z, w = roots_legendre(order)
    z = np.repeat(z, 2 * order)
    phi = np.tile(np.arange(2 * order), order) * np.pi / order
    r = np.sqrt(1 - z**2)
    direction = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    f = pattern(problem, result, direction)
    integral = np.repeat(w, 2 * order) * np.pi / order @ ((np.abs(f) ** 2).sum(axis=1))
    return K**2 * ETA / (32 * np.pi**2) * integral
