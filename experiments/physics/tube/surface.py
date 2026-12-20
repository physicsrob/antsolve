"""Axisymmetric Galerkin calculation for open PEC cylinders joined by annuli."""

from dataclasses import dataclass
from functools import cache
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipe, ellipkm1

# Match the constants in the independent spectral control.
ETA = 376.73
TWOPI = 6.283185308


def wavenumber(mhz):
    return TWOPI * mhz / 299.8


@dataclass(frozen=True)
class Dipole:
    ends: tuple  # axial breakpoints, m
    radii: tuple  # one per interval, m
    counts: tuple  # original axial cuts
    feed: int  # index of the driven leg
    mhz: float

    def mesh(self, scale, depth):
        """Add a radial leg at every jump. Refine each side of every breakpoint."""
        points, counts = [(self.ends[0], self.radii[0])], []
        for end, a, n in zip(self.ends[1:], self.radii, self.counts, strict=True):
            if a != points[-1][1]:
                points.append((points[-1][0], a))
                counts.append(2 * scale)
            points.append((end, a))
            counts.append(n * scale)
        points = np.asarray(points)
        delta = np.diff(points, axis=0)
        widths = np.linalg.norm(delta, axis=1) / counts
        # Match the shortest cells on either side of each corner, including
        # very shallow steps and wide feed legs.
        edges = np.minimum(np.r_[widths[0], widths], np.r_[widths, widths[-1]])
        cells = []
        for p, d, n, h, left, right in zip(points[:-1], delta, counts, widths, edges, edges[1:]):

            def knots(short):
                extra = int(np.ceil(np.log2(h / short)))
                return 2.0 ** -np.arange(1, 1 + depth + extra)

            fractions = np.unique(np.r_[np.arange(n), knots(left), n - knots(right)]) / n
            cells.append(p + fractions[:, None] * d)
        nodes = np.vstack((*cells, points[-1]))
        z = nodes[:, 0]
        lo, hi = self.ends[self.feed : self.feed + 2]
        source = np.where((z[:-1] >= lo) & (z[1:] <= hi), np.diff(z) / (hi - lo), 0)
        assert abs(source.sum() - 1) < 1e-12
        return Mesh(nodes, source)


@cache
def gauss(order):
    x, w = leggauss(order)
    return (x + 1) / 2, w / 2


@cache
def pairs(kind, order):
    """Gauss coordinates and weighted products for the four local hat pairs."""
    x, w = gauss(order)
    u, v = np.meshgrid(x, x)
    u, v, w = u.ravel(), v.ravel(), np.outer(w, w).ravel()
    if kind == "self":
        # Difference v^5 and midpoint run over one triangle. Reflect it.
        s, t = (1 - v**5) * u, (1 - v**5) * u + v**5
        w = w * 5 * v**4 * (1 - v**5)
        s, t, w = np.r_[s, t], np.r_[t, s], np.tile(w, 2)
    elif kind == "joint":
        # Two Duffy triangles, distances from the common corner scaled by u².
        a, b = u**2, u**2 * v
        s, t, w = 1 - np.r_[a, b], np.r_[b, a], np.tile(w * 2 * u**3, 2)
    else:
        s, t = u, v
    hats = np.stack(((1 - s) * (1 - t), (1 - s) * t, s * (1 - t), s * t), axis=-1)
    return s, t, w, w[:, None] * hats


def green(a, b, d2, k, order, radial):
    """Azimuthal means of exp(−jkR)/R and cos(phi) exp(−jkR)/R."""
    span = 4 * a * b
    far2 = d2 + span
    elliptic = ellipkm1(d2 / far2)
    factor = 2 / (pi * np.sqrt(far2))
    # The static singularity is in the elliptic integral. Integrate only
    # the bounded propagation remainder, graded towards coincident azimuth.
    x, w = gauss(order)
    phi = pi * x**2
    r = np.sqrt(d2[..., None] + span[..., None] * np.sin(phi / 2) ** 2)
    remainder = (-2 * np.sin(k * r / 2) ** 2 - 1j * np.sin(k * r)) / r
    g = factor * elliptic + remainder @ (2 * x * w)
    if not radial:
        return g, None
    m = span / far2
    cosine = elliptic + 2 * ((1 - m) * elliptic - ellipe(m)) / m
    return g, factor * cosine + remainder @ (2 * x * w * np.cos(phi))


@dataclass(frozen=True)
class Mesh:
    nodes: np.ndarray  # (z, radius) in m
    drive: np.ndarray  # integrated voltage per panel

    @property
    def axial(self):
        return np.diff(self.nodes[:, 0]) != 0

    def matrices(self, mhz, boost=0):
        """Return complete and radial-vector-potential parts in ohms."""
        k = wavenumber(mhz)
        p = self.nodes[:-1]
        d = np.diff(self.nodes, axis=0)
        h = np.linalg.norm(d, axis=1)
        i, j = np.triu_indices(len(h))
        center = p + d / 2
        distance = np.linalg.norm(center[i] - center[j], axis=1)
        far = distance > 4 * np.maximum(h[i], h[j])
        radial = ~self.axial[i] & ~self.axial[j]
        block = np.empty((len(i), 4), complex)
        radial_part = np.zeros_like(block)
        for kind, mask, order, angles in (
            ("self", i == j, 12, 12),
            ("joint", j == i + 1, 10, 12),
            ("near", (j > i + 1) & ~far, 7, 10),
            ("far", (j > i + 1) & far, 3, 6),
        ):
            s, t, w, hats = pairs(kind, order + boost)
            batch = max(1, 32000 // len(w))
            for rings in (False, True):
                chosen = np.flatnonzero(mask & (radial == rings))
                for start in range(0, len(chosen), batch):
                    ids = chosen[start : start + batch]
                    u, v = i[ids, None], j[ids, None]
                    a = p[u, 1] + d[u, 1] * s
                    b = p[v, 1] + d[v, 1] * t
                    if kind == "self":
                        d2 = (h[u] * (s - t)) ** 2
                    else:
                        dz = (p[u, 0] - p[v, 0]) + (d[u, 0] * s - d[v, 0] * t)
                        d2 = dz**2 + (a - b) ** 2
                    g, c = green(a, b, d2, k, angles + boost, rings)
                    # One signed arclength derivative on each side cancels
                    # both lengths in the scalar-potential term.
                    q = (g @ w)[:, None] * np.array([-1, 1, 1, -1])
                    if rings:
                        term = k**2 * d[u, 1] * d[v, 1] * (c @ hats)
                        radial_part[ids] = term
                    else:
                        term = k**2 * d[u, 0] * d[v, 0] * (g @ hats)
                    block[ids] = term + q

        def assemble(terms):
            z = np.zeros((len(h) + 1, len(h) + 1), complex)
            terms[i == j] *= 0.5
            for t, a, b in zip(terms.T, [0, 0, 1, 1], [0, 1, 0, 1]):
                z[i + a, j + b] += t
            return 1j * ETA / (4 * pi * k) * (z + z.T)

        return assemble(block), assemble(radial_part)

    def solve(self, mhz, boost=0):
        """Resolve shoulders, then constrain their currents with or without radial flux."""
        z, radial = self.matrices(mhz, boost)
        rhs = (np.r_[0, self.drive] + np.r_[self.drive, 0]) / 2
        index = np.r_[0, self.axial.cumsum()]
        unique = np.r_[True, self.axial].nonzero()[0]

        def solution(matrix, drive, nodes):
            current = np.r_[0, np.linalg.solve(matrix[1:-1, 1:-1], drive[1:-1]), 0][nodes]
            return 1 / (rhs @ current), current

        def merge(matrix):
            return np.add.reduceat(np.add.reduceat(matrix, unique, axis=0), unique, axis=1)

        models = {"shell": solution(z, rhs, slice(None))}
        if not self.axial.all():
            b = np.add.reduceat(rhs, unique)
            bridge = merge(z)
            models["bridge"] = solution(bridge, b, index)
            models["tied"] = solution(bridge - merge(radial), b, index)
        return models
