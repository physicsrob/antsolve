"""Independent collocation of the magnetic Green identity above a PEC flange.

This file uses only NumPy and SciPy. No meridian mesh, line eigenfunctions,
PML or far-field machinery are shared with the finite element solution.
The upper medium is vacuum and the rod is a continuation of the pin.
"""

from math import log, pi, sqrt

import numpy as np
from scipy import linalg, special

ETA = 376.73


def _ring(r, z, s, w, k, kind):
    """Ring harmonic m=1 and the rod's double-layer combination.

    The target has coordinates r,z. The source coordinates are s,w.
    Take the Laplace singularity out exactly before angular integration.
    """
    dz = w - z
    near2 = (r - s) ** 2 + dz**2
    far2 = (r + s) ** 2 + dz**2
    a = r * r + s * s + dz * dz
    b = 2 * r * s
    d = np.sqrt(far2)
    K = special.ellipkm1(near2 / far2)
    E = special.ellipe(1 - near2 / far2)
    i0 = 4 * K / d
    i1 = (a * i0 - 4 * d * E) / b
    j1 = (a * 4 * E / (d * near2) - i0) / b
    if kind == "side":
        value = (i1 + ((r - s) * (r + s) + dz * dz) * j1) / (2 * s)
    elif kind == "cap":
        value = -dz * j1
    else:
        value = i1
    result = value.astype(complex)
    x, wt = np.polynomial.legendre.leggauss(14)
    for theta, weight in zip(pi * (1 + x) / 2, pi * wt, strict=True):
        c = np.cos(theta)
        rsep = np.sqrt(near2 + b * (1 - c))
        arg = -1j * k * rsep
        rest = np.expm1(arg)
        if kind == "aperture":
            part = rest / rsep
        else:
            der = (arg + (arg - 1) * rest) / rsep**3
            if kind == "side":
                part = der * (s - r * c) + rest / (rsep * s)
            else:
                part = der * dz
        result += weight * c * part
    return np.stack((result * r / (4 * pi), value * r / (4 * pi)), axis=0)


def _points(edges, order):
    """Split each source at its collocation midpoint and grade to the singularity."""
    t, w = np.polynomial.legendre.leggauss(order)
    t = (1 + t) / 2
    centre = (edges[1:] + edges[:-1]) / 2
    half = np.diff(edges) / 2
    points = centre[:, None] + half[:, None] * np.r_[-(t**3), t**3]
    weight = half[:, None] * np.tile(1.5 * w * t**2, 2)
    return points, weight


def _flux(edges, k, fill):
    """Independent radial finite volumes for the outgoing line admittance."""
    centre = (edges[1:] + edges[:-1]) / 2
    weights = np.log(edges[1:] / edges[:-1])
    d = np.diff(np.eye(len(centre)), axis=0)
    A = d.T @ (d / (edges[1:-1] * np.diff(centre))[:, None])
    # Remove the constant null mode analytically.
    null = linalg.null_space(weights[None])
    vals, vecs = linalg.eigh(null.T @ A @ null, null.T @ (weights[:, None] * null))
    ev = null @ vecs
    decay = np.sqrt(vals - k**2 * fill)
    beta = k * sqrt(fill)
    modes = (ev * decay) @ ev.T + 1j * beta / weights.sum()
    return weights, modes * weights[None, :] / fill


def solve(a, b, h, fill, x, n=12, order=8, degree=2):
    """Piecewise polynomial rod boundary with a separate line discretization."""

    def grade(start, stop, size):
        t = np.linspace(0, 1, size + 1)
        return start + (stop - start) * np.sin(pi * t / 2) ** 2

    def mid(edges):
        return (edges[:-1] + edges[1:]) / 2

    k = pi * x / h
    side = grade(0, h, 4 * n)
    cap = grade(0, a, n)
    slot = grade(a, b, n)
    r = np.r_[np.full(4 * n, a), mid(cap), mid(slot)][:, None, None]
    z = np.r_[mid(side), np.full(n, h), np.zeros(n)][:, None, None]

    def ring(edges, kind):
        nodes, weight = _points(edges, order)
        if kind == "side":
            val = _ring(r, z, a, nodes, k, kind) + _ring(r, z, a, -nodes, k, kind)
        elif kind == "cap":
            val = _ring(r, z, nodes, h, k, kind) - _ring(r, z, nodes, -h, k, kind)
        else:
            val = 2 * _ring(r, z, nodes, 0, k, kind)
        if kind == "aperture":
            return (val[0] * weight).sum(-1)
        # Locally interpolate rod current at the quadrature nodes.
        centres = mid(edges)
        start = np.clip(np.arange(len(centres)) - degree // 2, 0, len(centres) - degree - 1)
        cols = start[:, None] + np.arange(degree + 1)
        output = np.zeros(val.shape[1:3], complex)
        for j in range(degree + 1):
            basis = weight.copy()
            for t in range(degree + 1):
                if t != j:
                    other = centres[cols[:, t], None]
                    basis *= (nodes - other) / (centres[cols[:, j], None] - other)
            np.add.at(output.T, cols[:, j], (val[0] * basis).sum(-1).T)
        return output, (val[1].real * weight).sum((-1, -2))

    side_term, side_static = ring(side, "side")
    cap_term, cap_static = ring(cap, "cap")
    weak = np.hstack([side_term, cap_term])
    single = ring(slot, "aperture")
    weights, modal = _flux(slot, k, fill)
    z0 = ETA * log(b / a) / (2 * pi * sqrt(fill))
    rhs = single.sum(1) * (2j * k / (sqrt(fill) * z0))
    # Smooth rod faces see the half jump. The Neumann image identity
    # evaluated at the aperture has no double layer on the plane.
    jumps = np.r_[np.full(5 * n, 0.5), np.ones(n)]
    # Subtract target current times the exact static identity. A unit
    # current in the rod has the magnetic field of a finite line segment.
    line = 0.5 * ((h - z) / np.hypot(r, h - z) + (h + z) / np.hypot(r, h + z))
    remainder = jumps - 1 + line.ravel() - side_static - cap_static
    operator = np.diag(jumps - remainder) + np.hstack([-weak, single @ modal])
    q = np.linalg.solve(operator, rhs)
    current = weights @ q[-n:] / weights.sum()
    return current / (2 * (2 - z0 * current))
