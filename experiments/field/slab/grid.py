"""Electric field averages on rectangular arrays of cubic material cells."""

from dataclasses import dataclass
from functools import cached_property
from itertools import combinations_with_replacement

import numpy as np
from scipy.fft import fftn, ifftn

from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.tables import ETA
from ...physics.volume.vie import _dyads

SIZE = (1.2, 0.15, 2.4)
CENTER = (0.0, 0.301, 2.5)
EPS = 4 - 0.2j


@dataclass(frozen=True)
class Grid:
    """An 8n by n by 16n slab. Translation leaves its internal dyadic unchanged."""

    n: int
    order: int = 8

    def __post_init__(self):
        if self.n < 1 or self.order < 6:
            raise ValueError(
                "positive thickness count and singular quadrature of at least six required"
            )

    @property
    def shape(self):
        return (8 * self.n, self.n, 16 * self.n)

    @property
    def h(self):
        return SIZE[1] / self.n

    @property
    def alpha(self):
        return 1j * K * self.h**3 / ETA

    @cached_property
    def axes(self):
        return tuple(self.h * (np.arange(m) - (m - 1) / 2) for m in self.shape)

    @cached_property
    def points(self):
        return np.stack(np.meshgrid(*self.axes, indexing="ij"), axis=-1).reshape(-1, 3)

    def octant(self):
        """Use the singular, distributional weak form for all self and neighboring interactions."""
        offsets = np.indices(self.shape).reshape(3, -1).T
        permutation = offsets.argsort(axis=1).argsort(axis=1)
        wedge, ids = np.unique(np.sort(offsets, axis=1), axis=0, return_inverse=True)
        orders = np.select(
            (wedge[:, -1] <= 3, wedge[:, -1] <= 8),
            (self.order, self.order - 3),
            default=max(3, self.order - 4),
        )
        values = np.empty((len(wedge), 3, 3), complex)
        for order in np.unique(orders):
            idx = np.flatnonzero(orders == order)
            values[idx] = _dyads(wedge[idx], K * self.h, int(order))
        blocks = values[ids.reshape(-1, 1, 1), permutation[:, :, None], permutation[:, None, :]]
        return blocks.reshape(*self.shape, 3, 3)

    @cached_property
    def spectra(self):
        """Six reciprocal dyadic entries on a twice-padded Cartesian lattice."""
        octant = self.octant()
        address, sign = [], []
        for i, m in enumerate(self.shape):
            x = np.arange(2 * m)
            x[m:] -= 2 * m
            x[m] = 0  # Unused central plane in the zero-padded convolution.
            address.append(abs(x))
            dimensions = [1, 1, 1]
            dimensions[i] = 2 * m
            sign.append(np.where(x >= 0, 1, -1).reshape(dimensions))
        result = {}
        for i, j in combinations_with_replacement(range(3), 2):
            kernel = octant[..., i, j][np.ix_(*address)]
            if i != j:
                kernel *= sign[i]
                kernel *= sign[j]
            result[i, j] = fftn(kernel, overwrite_x=True)
        return result

    def apply(self, source):
        """G acting on the contrast times E. No periodic images."""
        if source.shape != (np.prod(self.shape), 3):
            raise ValueError("expected three components at every material cell")
        axes = (1, 2, 3)
        padded = tuple(2 * m for m in self.shape)
        fourier = fftn(source.T.reshape(3, *self.shape), s=padded, axes=axes)
        scattered = np.zeros_like(fourier)
        for (i, j), table in self.spectra.items():
            scattered[i] += table * fourier[j]
            if i != j:
                scattered[j] += table * fourier[i]
        del fourier
        out = ifftn(scattered, axes=axes, overwrite_x=True)
        x, y, z = self.shape
        return out[:, :x, :y, :z].reshape(3, -1).T

    def far(self, moments, directions, center):
        """Integrate the pulse Fourier transform with the phase of the translated grid."""
        m = moments.reshape(*self.shape, 3)
        result = np.empty_like(directions, complex)
        for start in range(0, len(directions), 32):
            sl = slice(start, start + 32)
            x, y, z = [
                np.exp(1j * K * directions[sl, i : i + 1] * a) for i, a in enumerate(self.axes)
            ]
            yz = np.tensordot(x, m, axes=1)
            result[sl] = np.einsum("bi,bj,bijc->bc", y, z, yz)
        sz = np.sinc(K * self.h * directions / (2 * np.pi)).prod(axis=1)
        phase = np.exp(1j * K * (directions @ center))
        transverse = result - directions * (directions * result).sum(axis=1, keepdims=True)
        return (-1j * K * ETA / (4 * np.pi)) * (phase * sz)[:, None] * transverse

    def plane(self, direction, pol, center):
        """Cell averages for a unit plane wave incoming from direction."""
        scale = np.sinc(K * self.h * direction / (2 * np.pi)).prod()
        phase = np.exp(1j * K * ((self.points + center) @ direction))
        return (scale * phase)[:, None] * pol
