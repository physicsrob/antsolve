"""Independent surface integrals on triangle and tube panels."""

from math import pi

import numpy as np

from antsolve.solvers.joint.types import ETA


def samples(surface, coeff):
    """Current times area at tensor-product Gauss nodes on each face."""
    x, w = np.polynomial.legendre.leggauss(10)
    a, b = np.meshgrid((1 + x) / 2, (1 + x) / 2)
    nodes = np.stack((1 - a, (1 - b) * a, b * a), axis=-1).reshape(-1, 3)
    # The collapsed coordinate in this parameterization has Jacobian a.
    weights = (np.outer(w, w) * a / 2).ravel()
    xyz = surface.xyz
    p = nodes @ xyz
    label = surface.mapping
    outward = np.sign(label) * coeff[np.abs(label) - 1]
    currents = np.einsum("ti,tqid->tqd", outward, p[:, :, None] - xyz[:, None])
    return p.reshape(-1, 3), (0.5 * currents * weights[None, :, None]).reshape(-1, 3)


def direct(target, source, k, shift):
    """Return reactions against direct dyadic fields without integration by parts."""
    x, jt = target
    y, js = source
    d = x[:, None, :] - y[None, :, :] + shift
    radius = np.linalg.norm(d, axis=-1)
    u = k * radius
    g = np.exp(-1j * u) / (4 * np.pi * radius)
    a = g * (u**2 - 1 - 1j * u) / (radius**2)
    b = g * (3 + 3j * u - u**2) / (radius**4)
    c = g * (1 + 1j * u) / (radius**2)
    projection = np.einsum("qpd,pd->qp", d, js)
    e = -1j * ETA / k * (a @ js + np.einsum("qp,qpd->qd", b * projection, d))
    h = np.einsum("qp,qpd->qd", c, np.cross(js[None], d))
    return -np.sum(jt * e), -ETA * np.sum(jt * h)


def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (1 + x) / 2, w / 2


def panel(tube, i, radius):
    """Tensor grid in physical arclength and azimuth with explicit normals."""
    u, w = gauss(24)
    phi = 2 * pi * np.arange(32) / 32
    center, _, e, f = tube.frame(i, u)
    normal = e[:, None] * np.cos(phi[:, None]) + f[:, None] * np.sin(phi[:, None])
    points = center[:, None] + radius * normal
    basis = np.ones((len(u), len(phi), 2 * tube.m + 2))
    for m in range(1, tube.m + 1):
        basis[:, :, 2 * m - 1] = np.cos(m * phi)
        basis[:, :, 2 * m] = np.sin(m * phi)
    basis[:, :, -1] = 1 - 2 * u[:, None]
    weights = w[:, None, None] * (tube.length[i] / len(phi)) * basis
    return points.reshape(-1, 3), normal.reshape(-1, 3), weights.reshape(-1, basis.shape[-1])


def kernel(r2, k):
    """Real parts of the outgoing Green function and its gradient coefficient."""
    r = np.sqrt(r2)
    phase = -1j * k * r
    value = np.exp(phase) / (4 * pi * r)
    return value.real, ((phase - 1) * value / r2).real
