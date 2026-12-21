"""Independent collocation of the magnetic Green identity above a PEC flange.

This file uses only NumPy and SciPy. No meridian mesh, line eigenfunctions,
PML or far-field machinery are shared with the finite element solution.
The rod is a continuation of the pin in vacuum or in an annular jacket.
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
    single = i1.astype(complex)
    x, wt = np.polynomial.legendre.leggauss(14)
    for theta, weight in zip(pi * (1 + x) / 2, pi * wt, strict=True):
        c = np.cos(theta)
        rsep = np.sqrt(near2 + b * (1 - c))
        arg = -1j * k * rsep
        rest = np.expm1(arg)
        if kind == "aperture":
            part = rest / rsep
        else:
            single += weight * c * rest / rsep
            der = (arg + (arg - 1) * rest) / rsep**3
            if kind == "side":
                part = der * (s - r * c) + rest / (rsep * s)
            else:
                part = der * dz
        result += weight * c * part
    return result * r / (4 * pi), value * r / (4 * pi), single * r / (4 * pi)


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


def _mid(edges):
    return (edges[:-1] + edges[1:]) / 2


def _grade(start, stop, size):
    t = np.linspace(0, 1, size + 1)
    return start + (stop - start) * np.sin(pi * t / 2) ** 2


class Surface:
    def __init__(self, r, z, k, order, degree):
        self.r, self.z = r[:, None, None], z[:, None, None]
        self.k, self.order, self.degree = k, order, degree

    def aperture(self, slot):
        pts, weights = _points(slot, self.order)
        val = _ring(self.r, self.z, pts, 0, self.k, "aperture")
        return (2 * val[0] * weights).sum(-1)

    def layers(self, edges, kind, position):
        """Single layer, inward-facing double layer, and static row sum."""
        r, z, k = self.r, self.z, self.k
        nodes, weight = _points(edges, self.order)
        if kind == "side":
            ds, st, ss = _ring(r, z, position, nodes, k, kind)
            di, si, ss_i = _ring(r, z, position, -nodes, k, kind)
            sign = 1
        else:
            ds, st, ss = _ring(r, z, nodes, position, k, kind)
            di, si, ss_i = _ring(r, z, nodes, -position, k, kind)
            sign = -1
        val = np.stack((ss + ss_i, ds + sign * di))
        static = ((st + sign * si) * weight).sum((-1, -2))

        # Locally interpolate unknown boundary traces at quadrature nodes.
        degree = self.degree
        centres = _mid(edges)
        start = np.clip(np.arange(len(centres)) - degree // 2, 0, len(centres) - degree - 1)
        cols = start[:, None] + np.arange(degree + 1)
        output = np.zeros(val.shape[:-1], complex)
        for j in range(degree + 1):
            basis = weight.copy()
            for t in range(degree + 1):
                if t != j:
                    other = centres[cols[:, t], None]
                    basis *= (nodes - other) / (centres[cols[:, j], None] - other)
            np.add.at(output.T, cols[:, j], (val * basis).sum(-1).T)
        return output[0], output[1], static

    def exterior(self, h):
        # Exact static contribution of the axial line above the rod,
        # including its image, for a constant target Q.
        r, z = self.r, self.z
        line = 0.5 * ((h - z) / np.hypot(r, h - z) + (h + z) / np.hypot(r, h + z))
        return 1 - line.ravel()


def solve(a, b, h, fill, x, n=12, order=8, degree=2, upper=None):
    """If upper is supplied, solve the full dielectric transmission problem."""
    k = pi * x / h
    side = _grade(0, h, 4 * n)
    cap = _grade(0, a, n)
    slot = _grade(a, b, n)
    weights, modal = _flux(slot, k, fill)
    z0 = ETA * log(b / a) / (2 * pi * sqrt(fill))
    drive = 2j * k / (sqrt(fill) * z0)

    if upper is None:
        r = np.r_[np.full(4 * n, a), _mid(cap), _mid(slot)]
        z = np.r_[_mid(side), np.full(n, h), np.zeros(n)]
        air = Surface(r, z, k, order, degree)
        _, dc, ac = air.layers(cap, "cap", h)
        _, ds, ass = air.layers(side, "side", a)
        launch = air.aperture(slot)
        # Half jump on metal, unit coefficient on the aperture. After
        # static subtraction both use the same diagonal expression.
        diag = air.exterior(h) + ac + ass
        matrix = np.diag(diag) + np.hstack([-ds, -dc, launch @ modal])
        q = np.linalg.solve(matrix, launch.sum(1) * drive)
        trace = q[-n:]
    else:
        # Two regions share Q and F=(1/epsilon) dQ/dn, with n pointing
        # out of the annulus into air. Scale F by h for conditioning.
        r = np.r_[np.full(4 * n, a), np.full(4 * n, b), _mid(slot), _mid(slot)]
        z = np.r_[_mid(side), _mid(side), np.full(n, h), np.zeros(n)]
        inner = Surface(r, z, k * sqrt(upper), order, degree)
        _, dm, am = inner.layers(side, "side", a)
        ss, ds, ast = inner.layers(side, "side", b)
        st, dt, at = inner.layers(slot, "cap", h)
        launch = inner.aperture(slot)
        # No axial line singularity inside the dielectric annulus.
        inside = np.diag(am - ast - at) + np.hstack([-dm, ds, dt, upper * launch @ modal])
        upper_rows = np.hstack([inside, np.zeros((10 * n, n)), -upper * np.hstack([ss, st]) / h])
        rhs = np.r_[upper * drive * launch.sum(1), np.zeros(6 * n)]

        r = np.r_[_mid(cap), np.full(4 * n, b), _mid(slot)]
        z = np.r_[np.full(n, h), _mid(side), np.full(n, h)]
        air = Surface(r, z, k, order, degree)
        _, dc, ac = air.layers(cap, "cap", h)
        ss, ds, ast = air.layers(side, "side", b)
        st, dt, at = air.layers(slot, "cap", h)
        outside = np.diag(air.exterior(h) + ac + ast + at) - np.hstack([dc, ds, dt])
        lower_rows = np.hstack(
            [
                np.zeros((6 * n, 4 * n)),
                outside[:, n:],
                np.zeros((6 * n, n)),
                outside[:, :n],
                ss / h,
                st / h,
            ]
        )
        q = np.linalg.solve(np.vstack([upper_rows, lower_rows]), rhs)
        trace = q[9 * n : 10 * n]
    current = weights @ trace / weights.sum()
    if not np.isfinite(current):
        raise ArithmeticError("invalid integral solution")
    return current / (2 * (2 - z0 * current))
