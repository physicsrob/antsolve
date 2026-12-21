"""Eliminate interior polarization fluxes, retaining both annular faces."""

import numpy as np
from scipy import linalg, sparse, special


def cuts(d, n):
    """n radial intervals per half, graded toward both circular edges."""
    t = 0.5 * np.linspace(0, 1, n + 1) ** 3
    return 1 + (d - 1) * np.r_[t, 1 - t[-2::-1]]


def _line(length):
    """Piecewise quadratic mass and derivative, and piecewise linear mass."""
    idx = 2 * np.arange(len(length))[:, None] + [0, 2, 1]
    i, j = np.broadcast_arrays(idx[:, :, None], idx[:, None, :])
    # Endpoint hats and the bubble 4t(1-t).
    mat = np.array([[1 / 3, 1 / 6, 1 / 3], [1 / 6, 1 / 3, 1 / 3], [1 / 3, 1 / 3, 8 / 15]])
    mass = sparse.coo_matrix(
        ((length[:, None, None] * mat).ravel(), (i.ravel(), j.ravel()))
    ).tocsr()
    rows = 2 * np.arange(len(length))[:, None] + [0, 0, 1]
    values = np.array([-1, 1, 4]) / length[:, None]
    diff = sparse.coo_matrix((values.ravel(), (rows.ravel(), idx.ravel()))).tocsr()
    linear = sparse.diags((length[:, None] * [1, 1 / 3]).ravel())
    return mass, diff, linear


def _radial(x):
    """Grams in dx/(2πx) and map to the linear cap charge basis."""
    h = np.diff(x)
    t, w = special.roots_legendre(12)
    t = (1 + t) / 2
    r = x[:-1, None] + h[:, None] * t
    weights = (h[:, None] * w / (4 * np.pi * r)).ravel()
    count = 2 * len(h) + 1
    local = np.eye(count)[2 * np.arange(len(h))[:, None] + [0, 2, 1]]
    value = np.array([1 - t, t, 4 * t * (1 - t)]).T @ local
    slope = np.array([-np.ones_like(t), np.ones_like(t), 4 * (1 - 2 * t)]).T @ local
    slope /= h[:, None, None]

    # η = (x²−1)/(d²−1) and all functions vanishing on the two walls.
    span = x[-1] ** 2 - 1
    eta = np.empty(count)
    eta[::2], eta[1::2] = (x**2 - 1) / span, -(h**2) / (4 * span)
    g = np.column_stack([eta, np.eye(count)[:, 1:-1]])
    f = np.column_stack([np.ones(len(weights)), -value.reshape(-1, count) @ g])
    a = slope.reshape(-1, count) @ g
    radial = (f.T * weights) @ f
    axial = (a.T * weights) @ a
    return radial, axial, _line(h)[1] @ g


def flux(tube, x):
    """Return material metric, bound-charge lift and indices with the caps blocked."""
    if tube.m or tube.curvature.any():
        raise ValueError("requires straight m=0 panels")
    # Work in units of a. Restore the length dimension on the energy.
    m, diff, h = _line(tube.length / tube.a)
    c = diff.T @ h
    k = c @ diff
    r, a, charge = _radial(x)
    n = 2 * tube.panels
    width = 2 * n + 1
    metric = np.zeros((width + 2 * (len(a) - 1),) * 2)
    base = metric[:width, :width]
    base[:] = sparse.bmat(
        [[r[0, 0] * h, r[0, 1] * c.T], [r[1, 0] * c, r[1, 1] * k + a[0, 0] * m]]
    ).toarray()

    # Derivatives of the wall-zero profiles are orthogonal to η' in dx/x.
    # A simultaneous diagonalization leaves independent axial pencils.
    values, modes = linalg.eigh(r[2:, 2:], a[1:, 1:])
    for j, (v, (u, w)) in enumerate(zip(values, modes.T @ r[2:, :2], strict=True)):
        pencil = (m + v * k).tocsr()
        link = sparse.hstack([u * c, w * k], format="csr")
        inside = pencil[1:-1, 1:-1]
        band = np.stack([np.pad(inside.diagonal(-s), (0, s)) for s in range(3)])
        # The two endpoints of each mode survive the elimination.
        end = [0, n]
        rhs = sparse.hstack([link[1:-1], pencil[1:-1, end]], format="csr")
        response = linalg.solveh_banded(band, rhs.toarray(), lower=True)
        base -= rhs[:, :width].T @ response[:, :width]
        caps = slice(width + 2 * j, width + 2 * j + 2)
        cross = link[end].toarray() - rhs[:, -2:].T @ response[:, :width]
        metric[caps, :width], metric[:width, caps] = cross, cross.T
        metric[caps, caps] = pencil[end][:, end].toarray() - rhs[:, -2:].T @ response[:, -2:]

    # -u inside, u - dw₀/d(z/a) outside, and ±∂xΣg_j w_j at each end.
    trace = np.zeros((2 * n + 2 * len(charge), len(metric)))
    trace[:n, :n] = -np.eye(n)
    trace[n : 2 * n, :n] = np.eye(n)
    trace[n : 2 * n, n:width] = -diff.toarray()
    profiles = np.column_stack([charge[:, 0], charge[:, 1:] @ modes])
    for j, sign in enumerate((-1, 1)):
        start = 2 * n + j * len(charge)
        nodes = np.r_[n + j * n, np.arange(width + j, len(metric), 2)]
        trace[start : start + len(charge), nodes] = sign * profiles
    # Match the usual variable order u, interior nodes, bubbles.
    blocked = np.r_[0:n, n + 2 : 2 * n : 2, n + 1 : 2 * n : 2]
    return (metric + metric.T) * (tube.a / 2), trace, blocked
