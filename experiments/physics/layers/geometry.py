"""Sphere in an even Cartesian grid. Exact cut volumes and radial derivatives."""

from itertools import product

import numpy as np


def _root(x):
    return np.sqrt(np.maximum(0, x))


def _curved(r, x, a, b):
    """Sphere area in 0 <= X <= x, Y >= a, Z >= b in the positive octant."""
    limit = _root(r * r - a * a - b * b)
    u = np.minimum(x, limit)
    v = _root(limit**2 - u**2)

    def primitive(p, q):
        # antiderivative of asin(p/sqrt(r²-u²)), avoiding 0/0 on an axis
        t = np.hypot(v, q)
        return u * np.arctan2(p, t) + p * np.arctan2(u, t) - r * np.arctan2(p * u, r * t)

    return r * (np.pi * u / 2 - primitive(a, b) - primitive(b, a))


def _flat(r, x, a, b):
    """Area inside the sphere at X=x, Y >= a and Z >= b."""
    q = r * r - x * x
    y, z = _root(q - b * b), _root(q - a * a)
    angle = np.arctan2(z, a) - np.arctan2(b, y)
    return np.where(q > a * a + b * b, (q * angle - a * (z - b) - b * (y - a)) / 2, 0)


def _cut(r, lo):
    """Unit cells cut by the sphere with lower corners lo in the first octant."""
    area = np.zeros(len(lo))
    faces = np.zeros_like(area)
    for offsets in product((0, 1), repeat=3):
        corner = (lo + offsets).T
        s = (-1) ** sum(offsets)
        area -= s * _curved(r, *corner)
        for axis in range(3):
            x, a, b = np.roll(corner, axis, axis=0)
            faces -= s * x * _flat(r, x, a, b)
    volume = (r * area + faces) / 3
    return volume, area


def fill(cube, radius):
    """Volume fraction and derivative per metre for a concentric ball."""
    if cube.n % 2 or not 0 < radius <= cube.side / 2:
        raise ValueError("expected even n and radius inside the grid")
    # Work in units of a cell width. Permutations and reflections share cuts.
    r = radius / cube.h
    lo = np.sort(np.rint(abs(cube.points) / cube.h - 0.5).astype(int), axis=1)
    full = ((lo + 1) ** 2).sum(axis=1) <= r * r
    cut = ~full & ((lo**2).sum(axis=1) < r * r)
    unique, idx = np.unique(lo[cut], axis=0, return_inverse=True)
    volume, area = _cut(r, unique)
    if np.any(volume < -1e-9) or np.any(volume > 1 + 1e-9) or np.any(area < -1e-9):
        raise ArithmeticError("invalid spherical cut")
    f = full.astype(float)
    derivative = np.zeros_like(f)
    f[cut] = np.clip(volume, 0, 1)[idx.ravel()]
    derivative[cut] = np.maximum(area, 0)[idx.ravel()] / cube.h
    return f, derivative
