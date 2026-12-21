"""Separated wire fields sampled in a box; reciprocal return by ordinary transpose."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial.legendre import leggauss

from ...assembly.wirecheck import reactions
from ...assembly.wirecheck.mast import K
from ...assembly.wirecheck.tables import ETA
from ...bends import surface
from ...physics.joint.interpolate import _tensor_product
from .grid import CENTER, SIZE

# The y margin permits centered differences without moving any field sample.
WIDTH = (SIZE[0], SIZE[1] + 0.004, SIZE[2])
PARTS = (2, 1, 4)


@dataclass(frozen=True)
class Rule:
    axial: int = 8
    angular: int = 8
    ratio: float = 1.5


def sources(tube, m, rule):
    """Current and normalized divergence functions on resolved quadrature patches."""
    if rule.angular <= m + 1 or rule.axial < 3 or rule.ratio <= 0:
        raise ValueError("insufficient source quadrature")
    # An arc of length l and curvature kappa lies within kappa*l^2/8 of its chord.
    end = tube.frame(np.arange(tube.n), 1.0)[0]
    padding = (np.linalg.norm(tube.curvature, axis=1) * tube.length**2 / 8)[:, None]
    low = np.minimum(tube.origin, end) - padding
    high = np.maximum(tube.origin, end) + padding
    distance = np.maximum(low - CENTER, np.subtract(CENTER, high)) - np.array(WIDTH) / 2
    clearance = np.linalg.norm(np.maximum(distance, 0), axis=1) - tube.a
    if np.min(clearance) <= 0:
        raise ValueError("wire and field sampling box overlap")
    divisions = np.maximum(1, np.ceil(tube.length / (rule.ratio * clearance)).astype(int))
    panels = np.repeat(np.arange(tube.n), divisions)
    sub = np.arange(len(panels)) - np.repeat(np.cumsum(divisions) - divisions, divisions)
    x, w = leggauss(rule.axial)
    u = ((sub[:, None] + (x + 1) / 2) / divisions[panels, None]).ravel()
    weights = ((tube.length / divisions)[panels, None] * w / (2 * rule.angular)).ravel()
    phi = np.arange(rule.angular) * 2 * np.pi / rule.angular
    maps = surface._maps(tube, m, True)
    return reactions.tests(
        tube,
        m,
        maps,
        np.repeat(panels, rule.axial * rule.angular),
        np.repeat(u, rule.angular),
        np.tile(phi, len(u)),
        np.repeat(weights, rule.angular),
    )


def electric(tube, m, targets, rule=Rule()):
    """Integrate k G J + grad(G) div(J)/k for each conductor basis."""
    xyz, weights = sources(tube, m, rule)
    div = weights[3]
    fields = np.empty((len(targets), 3, div.shape[0]), complex)
    block = max(1, 350000 // len(xyz))
    for start in range(0, len(targets), block):
        sl = slice(start, start + block)
        dr = targets[sl].T[:, None, :] - xyz.T[:, :, None]
        r2 = np.einsum("ijk,ijk->jk", dr, dr)
        r = np.sqrt(r2)
        g = (-1j * ETA / (4 * np.pi)) * np.exp(-1j * K * r) / r
        grad = -(1 + 1j * K * r) * g / r2
        for i, axis in enumerate(weights[:3]):
            fields[sl, i] = (K * (axis @ g) + div @ (grad * dr[i])).T
    return fields.reshape(-1, div.shape[0])


@dataclass(frozen=True)
class Axis:
    order: int
    size: float
    parts: int
    width: float
    center: float

    @cached_property
    def nodes(self):
        return np.cos(np.pi * (np.arange(self.order) + 0.5) / self.order)

    @property
    def points(self):
        return (
            self.center
            + self.width
            * (np.arange(self.parts)[:, None] + 0.5 + self.nodes / 2 - self.parts / 2).ravel()
            / self.parts
        )

    @cached_property
    def expansion(self):
        basis = cheb.chebvander(self.nodes, self.order - 1).T * (2 / self.order)
        basis[0] *= 0.5
        return basis

    def averages(self, count, shift=0.0, slope=False):
        """Cell averages and their exact shift derivatives on the interpolation polynomial."""
        if count % self.parts or abs(shift) > (self.width - self.size) / 2 + 1e-14:
            raise ValueError("the cells must stay inside each interpolation tile")
        if shift and self.parts != 1:
            raise ValueError("motion across interpolation tiles is unsupported")
        coord = (
            (np.linspace(-self.size / 2, self.size / 2, count // self.parts + 1) + shift)
            * 2
            / self.width
        )
        if slope:
            primitive = self.expansion
        else:
            primitive = cheb.chebint(self.expansion, axis=0, scl=self.width / (2 * self.parts))
        values = cheb.chebvander(coord, len(primitive) - 1) @ primitive
        return np.kron(np.eye(self.parts), np.diff(values, axis=0) * (count / self.size))

    def gauss(self):
        """Enough points to integrate the square of any interpolated field."""
        x, w = leggauss(self.order)
        shape = cheb.chebvander(x * self.size / self.width, self.order - 1) @ self.expansion
        return np.kron(np.eye(self.parts), shape), np.tile(
            w * self.size / (2 * self.parts), self.parts
        )


@dataclass(frozen=True)
class Sampler:
    orders: tuple = (10, 6, 8)

    @cached_property
    def axes(self):
        return tuple(
            Axis(*args) for args in zip(self.orders, SIZE, PARTS, WIDTH, CENTER, strict=True)
        )

    @cached_property
    def points(self):
        return np.stack(
            np.meshgrid(*(axis.points for axis in self.axes), indexing="ij"), axis=-1
        ).reshape(-1, 3)

    def maps(self, grid, shift=0.0, slope=False):
        return tuple(
            axis.averages(cells, shift if j == 1 else 0, slope and j == 1)
            for j, (axis, cells) in enumerate(zip(self.axes, grid.shape, strict=True))
        )

    def born(self, samples, current):
        """Unconjugated continuous E squared integrated over the unshifted wall."""
        maps, w = zip(*(axis.gauss() for axis in self.axes))
        e = _tensor_product(maps, samples)
        weight = np.prod(np.meshgrid(*w, indexing="ij"), axis=0).ravel()
        return -1j * K / (ETA * current**2) * (weight @ (e * e).sum(axis=1))


@dataclass(frozen=True)
class Coupling:
    sampler: Sampler
    matrix: np.ndarray
    cols: np.ndarray | None = None

    @classmethod
    def compute(cls, wire, sampler=Sampler(), rule=Rule()):
        return cls(sampler, electric(wire.tube, wire.angular, sampler.points, rule))

    def sample(self, current):
        if self.cols is not None:
            lifted = np.zeros(self.matrix.shape[1], complex)
            lifted[self.cols] = current
            current = lifted
        return self.matrix @ current

    def forward(self, maps, current):
        return _tensor_product(maps, self.sample(current))

    def transpose(self, maps, moments):
        values = _tensor_product([a.T for a in maps], moments)
        voltage = self.matrix.T @ values.ravel()
        return voltage[self.cols] if self.cols is not None else voltage
