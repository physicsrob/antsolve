"""Two equal cell grids with arbitrary relative translation and a positive air gap."""

from dataclasses import dataclass
from functools import cached_property
from itertools import combinations_with_replacement

import numpy as np
from scipy.fft import fftn, ifftn

from ...physics.volume.vie import Cube


def tent(order):
    """Gaussian rule for the difference of two independent uniform cell coordinates."""
    if order < 2:
        raise ValueError("use at least two quadrature nodes")
    # Orthogonalize monomials under 1-|u| on [-1,1], then diagonalize multiplication by u.
    p = np.arange(2 * order)
    mu = np.where(p % 2, 0.0, 2 / ((p + 1) * (p + 2)))
    j = np.arange(order)
    h = j[:, None] + j
    ortho = np.linalg.inv(np.linalg.cholesky(mu[h]))
    x, v = np.linalg.eigh(ortho @ mu[h + 1] @ ortho.T)
    return x, v[0] ** 2


def separated(offset, q, order):
    """Mean dyad G and its x derivative. Coordinates in cells, q=k h.

    offset points from the emitting cell center to the observation cell
    center. This strong form is used only for disjoint cells.
    """
    if np.any(np.max(abs(offset), axis=1) <= 1.0):
        raise ValueError("the strong dyad requires a positive gap")
    u, w = tent(order)
    nodes = np.stack(np.meshgrid(u, u, u, indexing="ij"), axis=0).reshape(3, -1)
    weights = np.prod(np.meshgrid(w, w, w, indexing="ij"), axis=0).ravel()
    out = np.empty((2, len(offset), 3, 3), complex)
    for pick in np.array_split(np.arange(len(offset)), 1 + len(offset) * len(weights) // 50000):
        # d = (receiver minus source) / h.  D(d) = a I + b d d^T.
        d = offset[pick].T[:, :, None] + nodes[:, None]
        r2 = np.einsum("ibq,ibq->bq", d, d)
        r = np.sqrt(r2)
        x = 1j * q * r
        g = np.exp(-x) * weights / (4 * np.pi * r * r2)
        a0 = -(x * x + x + 1)
        b0 = 3 + 3 * x + x * x
        a = g * a0
        b = g / r2 * b0
        da = (g / r2 * d[0]) * (-x * (2 * x + 1) - (3 + x) * a0)
        db = (g / r2**2 * d[0]) * (x * (2 * x + 3) - (5 + x) * b0)
        for i, j in combinations_with_replacement(range(3), 2):
            term = b * (d[i] * d[j])
            slope = db * (d[i] * d[j])
            if i == j:
                term += a
                slope += da
            if i == 0:
                slope += b * d[j]
            if j == 0:
                slope += b * d[i]
            out[0, pick, i, j] = out[0, pick, j, i] = term.sum(1)
            out[1, pick, i, j] = out[1, pick, j, i] = slope.sum(1)
    return out


@dataclass(frozen=True)
class Pair:
    """A and B have the same grid spacing. Neither center is snapped to a cell."""

    cube: Cube
    centers: np.ndarray
    order: int = 4

    def __post_init__(self):
        if np.shape(self.centers) != (2, 3) or np.max(abs(self.delta)) <= self.cube.side:
            raise ValueError("need two separated cubes")

    @property
    def delta(self):
        return np.subtract(*self.centers)

    @cached_property
    def spectra(self):
        """A from B, B from A, and the two derivatives with B moving along +x."""
        c = self.cube
        n = c.n
        axis = np.arange(2 * n - 1) - n + 1
        diff = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
        terms, slopes = separated(diff + self.delta / c.h, c.k * c.h, self.order)
        slopes *= -1 / c.h
        result = []
        for table in (terms, slopes):
            padded = np.zeros((2 * n,) * 3 + (3, 3), complex)
            padded[tuple(diff.T)] = table
            forward = fftn(padded, axes=(0, 1, 2))
            # Reciprocity reverses the displacement. This is an ordinary transpose.
            signed = -np.arange(2 * n)
            reverse = forward[np.ix_(signed, signed, signed)].swapaxes(-1, -2)
            result.append((forward, reverse))
        return result

    def apply(self, sources, *, omit=False, slope=False):
        """Apply G or dG/dx_B to the two polarization distributions, shape (2,n^3,3)."""
        if omit and slope:
            raise ValueError("a disabled coupling has no translation slope")
        n = self.cube.n
        axes = (1, 2, 3)
        source = fftn(sources.reshape(2, n, n, n, 3), s=(2 * n,) * 3, axes=axes)
        if slope:
            product = np.zeros_like(source)
        else:
            product = np.einsum("...ij,a...j->a...i", self.cube._spectrum, source)
        if not omit:
            for i, matrix in enumerate(self.spectra[int(slope)]):
                product[i] += np.einsum("...ij,...j->...i", matrix, source[1 - i])
        y = ifftn(product, axes=axes, overwrite_x=True)
        return y[:, :n, :n, :n].reshape(2, -1, 3)
