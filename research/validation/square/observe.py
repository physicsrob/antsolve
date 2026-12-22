"""Radiation and a transmit/receive reciprocity test on the full screen."""

from math import pi

import numpy as np
from scipy import linalg

from antsolve.solvers.joint import fields, metal
from antsolve.solvers.joint.types import ETA

from .sector import D4, matrix

# A wave from below, with no ray in any symmetry plane. With exp(+j omega t)
# the reception test and the outgoing radiation integral use the same phase.
DIRECTION = np.array([2.0, 1.0, -3.0]) / np.sqrt(14)
POLARIZATION = np.array([1.0, 1.0, 1.0]) / np.sqrt(3)


def _gauss(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return (1 + x) / 2, w / 2


def _moments(surface, j, order):
    """Integrate each signed edge basis on its two supporting triangles."""
    x, w = _gauss(order)
    a, b = np.meshgrid(x, x, indexing="ij")
    rule = np.stack((1 - a, a * b, a * (1 - b)), axis=-1).reshape(-1, 3)
    weights = (a * np.outer(w, w)).ravel()
    xyz = surface.xyz
    pos = rule @ xyz
    labels = surface.mapping
    flux = np.sign(labels)[:, :, None] * np.vstack((np.zeros(j.shape[1]), j))[abs(labels)]
    values = np.einsum("tfp,tqfi,q->tqip", flux, pos[:, :, None] - xyz[:, None], weights)
    return pos.reshape(-1, 3), values.reshape(-1, 3 * j.shape[1])


def _fourier(k, pos, values, rays):
    """Vector potential of the complete physical current, up to a common factor."""
    f = np.zeros((len(rays), 3, values.shape[1] // 3), complex)
    batch = max(1, 262144 // len(pos))
    for g in D4:
        for i in range(0, len(rays), batch):
            rows = slice(i, i + batch)
            phase = np.exp(1j * k * ((rays[rows] @ g.T) @ pos.T))
            f[rows] += g.T @ (phase @ values).reshape(len(phase), 3, -1)
    return f - rays[:, :, None] * np.einsum("ti,tip->tp", rays, f)[:, None, :]


def radiation(surface, k, j, *, source_order=4, polar=18, azimuth=64):
    """Upper and lower radiation forms in S. Each source has unit peak voltage."""
    if azimuth % 8:
        raise ValueError("azimuth count must be divisible by 8")
    n = azimuth // 8
    mu, w = _gauss(polar)
    mu = np.repeat(mu, n)
    weight = np.repeat(w * 2 * pi / n, n)
    phi = np.tile((np.arange(n) + 0.5) * (2 * pi / azimuth), polar)
    s = np.sqrt(1 - mu**2)
    top = np.column_stack((s * np.cos(phi), s * np.sin(phi), mu))
    rays = np.vstack((top, top * [1, 1, -1], DIRECTION))
    f = _fourier(k, *_moments(surface, j, source_order), rays)

    def gram(f):
        return ETA * (k / (4 * pi)) ** 2 * np.einsum("t,tip,tiq->pq", weight, f.conj(), f)

    return gram(f[: len(top)]), gram(f[len(top) : -1]), POLARIZATION @ f[-1]


def solve(ports, k, *, order=12, **quadrature):
    """Excite the terminals and the even part of an independent incoming wave."""
    s = ports[0].surface
    drives = np.column_stack([metal.drive(port) for port in ports])
    # Only the D4-even part of an arbitrary incident field couples to the
    # centered axial drive. Rotate the observation and the polarization.
    wave = (
        sum(
            fields.incident(s, k, np.zeros(3), DIRECTION @ g.T, POLARIZATION @ g.T).numpy()
            for g in D4
        )
        / 8
    )
    rhs = np.column_stack((drives, wave))
    z = matrix(s, k, order)
    j = linalg.solve(z, rhs, assume_a="sym")
    defect = np.linalg.norm(z @ j - rhs, axis=0) / np.linalg.norm(rhs, axis=0)
    y = 8 * drives.T @ j
    received, y = y[:, -1], y[:, :-1]
    upper, lower, transmitted = radiation(s, k, j[:, :-1], **quadrature)
    g = (y + y.conj().T) / 2
    accepted = g.diagonal().real
    if min(accepted) <= 0:
        raise ArithmeticError("nonpositive accepted power")
    return dict(
        impedance=2 / y.diagonal(),
        residual=defect.max(),
        reciprocity=np.max(abs(received / transmitted - 1)),
        balance=np.max(abs((upper + lower).diagonal().real / accepted - 1)),
        below=lower.diagonal().real / accepted,
    )
