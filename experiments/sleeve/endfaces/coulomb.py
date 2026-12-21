"""Axisymmetric Coulomb interactions between the annuli and the cylinders."""

import numpy as np
from scipy.special import ellipkm1, roots_legendre

from ...assembly.feed.kernel import rule


def _kernel(r, s, dist2):
    far2 = dist2 + 4 * r * s
    return ellipkm1(dist2 / far2) / (2 * np.pi**2 * np.sqrt(far2))


def _moments(u, v, w):
    return (w * np.array([np.ones_like(u), 1 - 2 * v, 1 - 2 * u, (1 - 2 * u) * (1 - 2 * v)])).T


def _flat(data):
    n, m = data.shape[:2]
    return data.reshape(n, m, 2, 2).transpose(0, 2, 1, 3).reshape(2 * n, 2 * m)


def _annuli(x, length, order):
    """Same face (including diagonal) and opposite face interactions."""
    h = np.diff(x)
    i, j = np.triu_indices(len(h))
    same = np.empty((len(h), len(h), 4))
    other = np.empty_like(same)
    for face, gap in ((same, 0), (other, length)):
        for separation, relation in enumerate(("equal", "next", "apart")):
            use = np.minimum(j - i, 2) == separation
            a, b = i[use], j[use]
            u, v, w = rule(order, relation if not gap else "apart")
            r = x[a, None] + h[a, None] * u
            s = x[b, None] + h[b, None] * v
            dr = h[a, None] * (u - v) if separation == 0 else r - s
            g = _kernel(r, s, dr**2 + gap**2)
            data = (h[a] * h[b])[:, None] * (g @ _moments(u, v, w))
            face[a, b], face[b, a] = data, data[:, [0, 2, 1, 3]]
    return _flat(same), _flat(other)


def _side(x, h, wall, order):
    """One cap against one cylindrical sheet. h starts at the touching rim."""
    y = np.r_[0, np.cumsum(h)]
    dx = np.diff(x)
    out = np.empty((len(dx), len(h), 4))
    t, w = roots_legendre(order)
    t, w = (1 + t) / 2, w / 2
    # Cluster on both axes toward their common corner, even when the
    # two adjoining panels have very different lengths.
    a, b = t**3, 3 * t**2 * w
    for i in range(len(dx)):
        for sel, v, wt in ((slice(0, 1), a, b), (slice(1, None), t, w)):
            u, wu = t, w
            if x[i] == wall:
                u, wu = a, b
            if x[i + 1] == wall:
                u, wu = 1 - a, b
            s, z = np.repeat(u, order), np.tile(v, order)
            weights = np.outer(wu, wt).ravel()
            r = x[i] + dx[i] * s
            depth = y[:-1][sel, None] + h[sel, None] * z
            g = _kernel(r, wall, (r - wall) ** 2 + depth**2)
            out[i, sel] = (dx[i] * h[sel, None]) * (g @ _moments(s, z, weights))
    return _flat(out)


def gram(tube, x, cylinders, order=16):
    """Append two annuli to the ordinary pair of Coulomb sheets."""
    h = tube.length / tube.a
    same, other = _annuli(x, h.sum(), order)
    caps = np.block([[same, other], [other, same]])
    links = []
    for end in (0, 1):
        depth = h[::-1] if end else h
        side = []
        for wall in x[[0, -1]]:
            block = _side(x, depth, wall, order)
            if end:
                block = block.reshape(len(block), -1, 2)[:, ::-1].reshape(block.shape)
                block[:, 1::2] *= -1
            side.append(block)
        links.append(np.hstack(side))
    cross = tube.a * np.vstack(links)
    return np.block([[cylinders, cross.T], [cross, tube.a * caps]])
