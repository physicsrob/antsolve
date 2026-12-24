"""NumPy quadrature of the field and edge terms for a pair of wires, in radians."""

import json
from functools import lru_cache

import numpy as np

from tests.fixtures import FIXTURES

real = np.longdouble


def vec(x):
    return np.asarray(x, dtype=real)


def norm(x):
    return np.sqrt(x @ x)


def basis(s):
    return np.stack((np.ones_like(s), np.sin(s), -2 * np.sin(s / 2) ** 2), -1)


def dbasis(s):
    return np.stack((np.zeros_like(s), np.cos(s), -np.sin(s)), -1)


@lru_cache(None)
def gauss(n):
    x = vec(np.polynomial.legendre.leggauss(n)[0])
    for _ in range(4):
        u, v = np.ones_like(x), x
        for k in range(2, n + 1):
            u, v = v, ((2 * k - 1) * x * v - (k - 1) * u) / k
        deriv = n * (u - x * v) / (1 - x * x)
        x -= v / deriv
    w = 2 / ((1 - x * x) * deriv**2)
    return x, w


def panel(edges, n):
    h = np.diff(edges) / 2
    m = edges[:-1] + h
    x, w = gauss(n)
    return (m[:, None] + h[:, None] * x).ravel(), (h[:, None] * w).ravel()


def outer(c, u, v, S, T, a, n):
    # Put resolution near either endpoint and the closest approach of the supporting lines.
    edges = {-S, S}

    def add(x, width):
        if -S < x < S:
            edges.add(x)
        while width < S + abs(x):
            for y in (x - width, x + width):
                if -S < y < S:
                    edges.add(y)
            width *= 3

    for t in (-T, T):
        offset = c - t * v
        center = -u @ offset
        add(center, np.hypot(a, norm(offset + center * u)))
    perp = u - (u @ v) * v
    base = c - (v @ c) * v
    if norm(perp) > 1e-12:
        x = -(perp @ base) / (perp @ perp)
        add(x, np.hypot(a, norm(base + x * perp)) / norm(perp))
    return panel(vec(sorted(edges)), n)


def fixtures(path=FIXTURES / "integrals/wire_reference.json"):
    data = json.loads(path.read_text())
    for row in data["cases"]:
        inputs = {k: row[k] for k in ("delta", "u", "v", "w", "S", "T", "a")}
        target = np.array([row["M"], row["dM"]], dtype=float)
        yield row["label"], inputs, target[..., 0] + 1j * target[..., 1]
