"""Separate smooth external fields from singular self-interactions.

Only sample in an empty box outside all metal. Store the metal field operator
at tensor Chebyshev points. Apply the three much smaller 1D averaging maps
after exciting the metal. The inverse reaction uses the exact transpose of
those maps. Moving or subdividing the cube never moves the sample points.
"""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.polynomial import chebyshev as cheb

CENTER = (-0.075, 0.025, 0.155)
SIDE = 0.08
ETA = 376.73


def grid(x, y, z):
    return np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape(-1, 3)


@dataclass(frozen=True)
class Region:
    order: int
    center: tuple = CENTER
    width: float = 0.084  # permits a displacement of 2 mm in either direction

    @cached_property
    def nodes(self):
        return np.cos(np.pi * (np.arange(self.order) + 0.5) / self.order)

    @cached_property
    def points(self):
        return grid(self.nodes, self.nodes, self.nodes) * (self.width / 2) + self.center

    @cached_property
    def expansion(self):
        # Map samples to T_j coefficients, with the constant mode counted once.
        c = cheb.chebvander(self.nodes, self.order - 1).T * (2.0 / self.order)
        c[0] *= 0.5
        return c

    def maps(self, n, side=SIDE, center=CENTER):
        """One average and one translation derivative per interval and axis."""
        if self.order < 2 or side <= 0 or n < 1:
            raise ValueError("need a positive cube and an interpolation order of at least two")
        h = side / n
        endpoints = np.linspace(-side / 2, side / 2, n + 1)
        x = ((np.subtract(center, self.center)[:, None] + endpoints) * 2) / self.width
        if np.abs(x).max() > 1 + 1e-13:
            raise ValueError("outside the interpolation region")
        # Integrate the cardinal basis once, then difference its primitive.
        a = cheb.chebint(self.expansion, axis=0, scl=self.width / 2)
        average = np.diff(cheb.chebvander(x, self.order) @ a, axis=1) / h
        slope = np.diff(cheb.chebvander(x, self.order - 1) @ self.expansion, axis=1) / h
        return Transfer(average, slope)


def _tensor_product(maps, values):
    """Apply the maps in x,y,z order and preserve the component index."""
    fields = values.reshape(*(a.shape[1] for a in maps), 3)
    for axis, mat in enumerate(maps):
        fields = np.moveaxis(np.tensordot(mat, fields, axes=(1, axis)), 0, axis)
    return fields.reshape(-1, 3)


@dataclass(frozen=True)
class Transfer:
    average: np.ndarray
    slope: np.ndarray

    def apply(self, values, *, axis=None):
        return _tensor_product(
            [self.slope[d] if d == axis else self.average[d] for d in range(3)], values
        )

    def transpose(self, moments):
        return _tensor_product(self.average.transpose(0, 2, 1), moments).ravel()


def air_targets(region, values, side=SIDE, center=CENTER):
    """Integrate interpolated E·E and its rigid translation derivative exactly."""
    # p-point Gauss integrates interpolated polynomials of degree 2p - 2.
    x, w = np.polynomial.legendre.leggauss(region.order)
    half = side / 2
    x0 = np.subtract(center, region.center)
    change = (2 / region.width) * (x0[:, None] + half * x)
    phi = cheb.chebvander(change, region.order - 1)
    f = _tensor_product(phi @ region.expansion, values)
    w3 = np.prod(grid(w, w, w), axis=-1) * half**3
    integral = (f * f).sum(axis=1) @ w3
    slopes = []
    grad = phi[..., :-1] @ cheb.chebder(region.expansion, scl=2 / region.width)
    for d in range(3):
        fp = _tensor_product(
            [grad[i] if i == d else phi[i] @ region.expansion for i in range(3)], values
        )
        slopes.append(2 * (f * fp).sum(axis=1) @ w3)
    return np.array([integral, *slopes])
