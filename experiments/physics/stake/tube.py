"""Galerkin comparison on an open PEC cylindrical current sheet crossing z=0."""

from math import pi

import numpy as np
from scipy.special import ellipkm1, j0, roots_legendre

from .cylinder import FEED, RADIUS, TOP, both, derivative, shape
from .radiation import moments, spectral_nodes
from .transmission import ETA, K, SOIL, panel


def rings(delta, eps):
    """Exact static ring average plus the bounded Helmholtz remainder."""
    x, w = roots_legendre(10)
    chord = 2 * RADIUS * np.sin((x + 1) * pi / 4)
    width = np.hypot(delta, 2 * RADIUS)
    static = (2 / pi) * ellipkm1((delta / width) ** 2) / width
    radius = np.hypot(delta[..., None], chord)
    dynamic = (np.expm1(-1j * K * np.sqrt(eps) * radius) / radius) @ (w / 2)
    return (static + dynamic) / (4 * pi)


def direct(edges, eps, order):
    """Galerkin integral of G and its weak charge term on one side.

    Change variables to axial separation. The remaining overlap is a polynomial
    of degree four, integrated exactly with three points. Treat the contact
    singularity with a quartic change of separation.
    """
    n = len(edges) - 1
    matrix = np.zeros((2 * n + 1,) * 2, dtype=complex)
    x, wx = panel(order, [0, 1])
    y, wy = panel(3, [0, 1])
    i, j = np.tril_indices(n)
    for start in range(0, len(i), 512):
        rows = i[start : start + 512]
        cols = j[start : start + 512]
        a, b = edges[rows], edges[rows + 1]
        c, d = edges[cols], edges[cols + 1]
        h, g = (b - a)[:, None], (d - c)[:, None]
        cuts = np.sort(np.stack([a - d, b - d, a - c, b - c]), axis=0).clip(min=0)
        block = np.zeros((len(rows), 3, 3), dtype=complex)
        for left, right in zip(cuts, cuts[1:]):
            width = (right - left)[:, None]
            touch = (left == 0)[:, None]
            sep = left[:, None] + width * np.where(touch, x**4, x)
            weight = wx * width * np.where(touch, 4 * x**3, 1)
            # Zero-width intervals have no logarithmic contribution.
            potential = rings(np.where(width == 0, 1, sep), eps)
            delta = (a - c)[:, None] - sep
            low, high = np.maximum(-delta, 0), np.minimum(h, g - delta)
            length = high - low
            t = low[..., None] + length[..., None] * y
            s, q = t / h[..., None], (t + delta[..., None]) / g[..., None]
            scalar = weight * potential * length

            def bilinear(test, source, scale):
                pair = test.swapaxes(-1, -2) @ (source * wy[:, None])
                return np.einsum("ij,ijab->iab", scalar * scale, pair)

            block += bilinear(shape(s), shape(q), 1)
            block -= bilinear(derivative(s), derivative(q), 1 / (K**2 * eps * h * g))
        test = rows[:, None] * 2 + np.arange(3)
        src = cols[:, None] * 2 + np.arange(3)
        np.add.at(matrix, (test[:, :, None], src[:, None, :]), block)
    return 1j * K * ETA * (matrix + matrix.T)


def transform(edges, w):
    """Transforms of all piecewise quadratic nodal functions, indexed away from z=0."""
    decay = 1j * K * w[:, None]
    h = np.diff(edges)
    a, b, c = moments(decay * h)
    scale = h * np.exp(-decay * edges[:-1])
    out = np.zeros((len(w), 2 * len(edges) - 1), dtype=complex)
    out[:, :-1:2] = (a - 3 * b + 2 * c) * scale
    out[:, 1::2] = (4 * b - 4 * c) * scale
    out[:, 2::2] += (2 * c - b) * scale
    return out


def interface(air_edges, soil_edges, order, periods, eps):
    """All TM image, transmission and shared derivative-trace terms in one block."""
    u, mu, weight, cutoff = spectral_nodes(order, periods)
    weight *= ETA * K**2 / (4 * pi) * j0(K * RADIUS * u) ** 2
    v = np.sqrt(eps - u**2 + 0j)
    v = np.where(v.imag > 0, -v, v)
    if eps == 1:
        v = mu
    r = (eps * mu - v) / (eps * mu + v)
    f = transform(air_edges, mu)
    g = transform(soil_edges, v)
    join = g.shape[1] - 1
    matrix = np.zeros((join + f.shape[1],) * 2, dtype=complex)
    air, soil = slice(join, None), slice(join, None, -1)
    for region, wave, medium, refl, basis in ((air, mu, 1, r, f), (soil, v, eps, -r, g)):
        image = weight * u**2 * refl / (wave * medium)
        matrix[region, region] += basis.T @ (image[:, None] * basis)
        # Zero-extension of each half adds a signed delta at the join.
        trace = -1j * (weight @ basis) / (K * medium)
        matrix[join, region] += trace
        matrix[region, join] += trace
        matrix[join, join] += (weight / (medium * wave * K**2)).sum()
    cross = f.T @ ((weight * 2 * u**2 / (eps * mu + v))[:, None] * g)
    matrix[air, soil] += cross
    matrix[soil, air] += cross.T
    # The 1/u terms and terms linear in either one-sided slope cancel at
    # the shared node. Restore the leading omitted Bessel-weighted tail.
    da = np.zeros(len(matrix))
    db = np.zeros(len(matrix))
    da[join : join + 3] = derivative(0) / air_edges[1]
    db[join - 2 : join + 1] = derivative(0)[::-1] / soil_edges[1]
    gamma = (eps - 1) / (eps + 1)
    leading = gamma * (np.outer(da, da) - np.outer(db, db) / eps)
    leading += 2 / (1 + eps) * (np.outer(da, db) + np.outer(db, da))
    leading[join, join] += 2 * K**2
    phase = K * RADIUS * cutoff
    tail = (1 + np.cos(2 * phase) / phase) / (2 * pi * phase * cutoff)
    return matrix + 1j * ETA / (4 * pi * K**2) * tail * leading


def solve(density=1, *, length=2, order=14, periods=32, eps=SOIL):
    """Current is continuous at the interface. Its two slopes are independent."""
    h = 0.75 / density
    soil = both(0, 2, h, density) * (length / 2)
    air = np.concatenate(
        [
            both(0, FEED[0], h, density)[:-1],
            both(*FEED, h, density)[:-1],
            both(FEED[1], TOP, h, density),
        ]
    )
    matrix = interface(air, soil, order, periods, eps)
    join = 2 * (len(soil) - 1)
    matrix[join:, join:] += direct(air, 1, order)
    matrix[join::-1, join::-1] += direct(soil, eps, order)
    edges = np.r_[-soil[::-1][:-1], air]
    center = (edges[:-1] + edges[1:]) / 2
    nodes = np.empty(len(matrix))
    nodes[::2], nodes[1::2] = edges, center
    flux = np.zeros_like(nodes)
    feed = np.where((center > FEED[0]) & (center < FEED[1]))[0]
    weights = np.diff(edges)[feed, None] * np.array([1, 4, 1]) / (6 * (FEED[1] - FEED[0]))
    np.add.at(flux, 2 * feed[:, None] + np.arange(3), weights)
    d = np.zeros((2, len(matrix)))
    d[0, join : join + 3] = derivative(0) / air[1]
    d[1, join - 2 : join + 1] = derivative(1) / soil[1]
    # Open rims. Compare an unconstrained solve with two constrained reactions.
    m = matrix[1:-1, 1:-1]
    response = np.linalg.solve(m, flux[1:-1])
    current = np.r_[0, response, 0]
    results = {}
    for label, ratio in (("free", None), ("physical", eps), ("equal", 1)):
        constrained = current
        if ratio is not None:
            trace = ratio * d[0] - d[1]
            change = np.r_[0, np.linalg.solve(m, trace[1:-1]), 0]
            constrained = current - change * ((trace @ current) / (trace @ change))
        results[label] = (1 / (flux @ constrained), d @ constrained)
    return results, nodes, current
