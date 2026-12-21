"""Equivalent point-current moments for testing smooth fields.

No current modes are removed. Interpolate the smooth test field along each
straight run or turn, then integrate that interpolant against every original
basis function. The singular free-space operator never uses this projection.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import roots_legendre

from experiments.assembly.wirecheck import mast, reactions
from experiments.bends import fields, surface

GAP = 0.050


@dataclass(frozen=True)
class Rule:
    order: int = 12
    around: int = 8


def nodes(order):
    return -np.cos(np.pi * (np.arange(order) + 0.5) / order)


def basis(x, order):
    """Chebyshev cardinal weights, also finite if a sample hits a node."""
    m = np.arange(order)
    v = np.cos(np.outer(np.arccos(np.clip(x, -1.0, 1.0)), m))
    w = np.cos(np.outer(m, np.arccos(nodes(order))))
    w[0] *= 0.5
    return (2 / order) * (v @ w)


@dataclass(frozen=True)
class Block:
    xyz: np.ndarray
    cols: np.ndarray
    matrix: np.ndarray


def sections(tube, rule):
    """Successive sections of the fixed doublet from the negative-x tip."""
    groups = ((0, 3), (4, 4), (5, 11), (12, 12), (13, 13), (14, 14), (15, 21), (22, 22), (23, 26))
    for a, b in groups:
        indices = np.flatnonzero((tube.section >= a) & (tube.section <= b))
        length = tube.length[indices].sum()
        cut = [0, length]
        n = rule.order
        if a in (5, 15):
            start = tube.origin[indices[0], 2]
            cut = sorted([0, length, *[abs(start - z) for z in (2, 4, 8)]])
        elif a == b:
            n = 8 if rule.order >= 10 else 6
        for lo, hi in zip(cut, cut[1:]):
            yield indices, lo, hi, n


def wire_panels(tube, m, rule):
    maps = surface._maps(tube, m, True)
    angles = rule.around
    phi = 2 * np.pi * np.arange(angles) / angles
    # Even the largest interpolant times a quadratic is integrated
    # exactly on each straight subinterval.
    x, w = roots_legendre(12)
    for indices, lo, hi, n in sections(tube, rule):
        first = indices[0]
        axis = lo + (hi - lo) * (nodes(n) + 1) / 2
        origin, _, e, f = tube.frame(first, axis / tube.length[first])
        xyz = origin[:, None, :] + tube.a * (
            e[:, None, :] * np.cos(phi)[:, None] + f[:, None, :] * np.sin(phi)[:, None]
        )
        steps = np.r_[0, np.cumsum(tube.length[indices])]
        left, right = np.maximum(lo, steps[:-1]), np.minimum(hi, steps[1:])
        used = right > left + 1e-13
        panels = indices[used]
        width = (right[used] - left[used]) / 2
        sample = left[used, None] + width[:, None] * (1 + x)
        weight = np.outer(width, w) / angles
        u = (sample - steps[:-1][used, None]) / tube.length[panels, None]
        _, test = reactions.tests(
            tube,
            m,
            maps,
            np.repeat(panels, angles * len(x)),
            np.repeat(u.ravel(), angles),
            np.tile(phi, u.size),
            np.repeat(weight.ravel(), angles),
        )
        cols = np.unique(np.concatenate([q.nonzero()[0] for q in test[:3]]))
        cardinal = np.kron(basis((sample.ravel() - lo) * (2 / (hi - lo)) - 1, n), np.eye(angles))
        mtx = np.stack([(q[cols] @ cardinal).T for q in test[:3]], axis=1)
        yield Block(xyz.reshape(-1, 3), cols, mtx.reshape(-1, len(cols)))


def support_panels(rod, rule):
    angles = rule.around + 2
    phi = 2 * np.pi * np.arange(angles) / angles
    ids = np.arange(rod.width)
    m = (ids + 1) // 2
    axial = fields.modes(phi, rod.angular)
    hoop = np.where(ids[None, :] % 2, np.sin(np.outer(phi, m)), -np.cos(np.outer(phi, m)))
    hoop[:, 0] = 1.0
    hoop[:, 1:] *= mast.RHO / m[None, 1:]
    u, v = rod.split(np.arange(rod.size))
    n = np.arange(rod.axial + 1)
    x, w = roots_legendre(rod.axial + 16)
    for low, high in ((2.0, 4.0), (4.0, 8.0), (8.0, 14.0)):
        lo, hi = np.arccos((np.array([high, low]) - mast.CENTER_Z) / mast.HALF)
        theta = lo + (hi - lo) * (1 + x) / 2
        z = mast.CENTER_Z + mast.HALF * np.cos(theta)
        cardinal = basis((z - low) * (2 / (high - low)) - 1, rule.order)
        integral = cardinal.T * w[None, :] * ((hi - lo) * mast.HALF / (2 * angles))
        f = integral @ (np.sin(np.outer(theta, n[1:])) * np.sin(theta[:, None]) / n[None, 1:])
        g = -integral @ np.cos(np.outer(theta, n))
        a = np.zeros((rule.order, angles, 3, rod.size))
        a[:, :, 2, u] = np.einsum("pn,aj->pajn", f, axial)
        for j, unit in enumerate((-np.sin(phi), np.cos(phi))):
            cross = np.einsum("pn,aj->pajn", g, unit[:, None] * hoop)
            a[:, :, j, v] = cross
            a[:, :, j, u[1:]] = -cross[:, :, 1:, 1:]
        xyz = np.empty((rule.order, angles, 3))
        xyz[..., 0] = mast.RADIUS * np.cos(phi)
        xyz[..., 1] = mast.axis(GAP) + mast.RADIUS * np.sin(phi)
        xyz[..., 2] = (low + (high - low) * (1 + nodes(rule.order)) / 2)[:, None]
        yield Block(xyz.reshape(-1, 3), np.arange(rod.size), a.reshape(-1, rod.size))


class Map:
    """Piecewise point-source map P and ordinary-transpose testing P^T."""

    def __init__(self, blocks, n):
        self.parts = []
        at = 0
        positions = []
        for block in blocks:
            positions.append(block.xyz)
            stop = at + block.matrix.shape[0]
            self.parts.append((slice(at, stop), block.cols, block.matrix))
            at = stop
        self.xyz = np.vstack(positions)
        self.n = n

    def points(self, coeff):
        full = np.zeros(self.n, complex)
        full[:] = coeff
        out = np.empty(self.xyz.size, complex)
        for sl, cols, p in self.parts:
            out[sl] = p @ full[cols]
        return out.reshape(-1, 3)

    def test(self, matrix):
        if matrix.shape[0] != self.xyz.size:
            raise ValueError("field does not match the point grid")
        out = np.zeros((self.n, matrix.shape[1]), complex)
        for sl, cols, p in self.parts:
            out[cols] += p.T @ matrix[sl]
        return out


def wire_map(wire, rule=Rule()):
    return Map(wire_panels(wire.tube, wire.angular, rule), len(wire.select(wire.angular)))


def rod_map(rod, rule=Rule()):
    return Map(support_panels(rod, rule), rod.size)
