"""Contour probes of the PEC condition, independent of the matrix integrator."""

import numpy as np
from scipy.spatial.distance import cdist

from ...bends.rwg import ETA


def _dot(a, b):
    return np.einsum("...d,...d->...", a, b)


def _static(tri, points):
    """Integrate 1/R and y/R by edge primitives in the source plane.

    y is the integration point relative to vertex 0. The observer may be in
    the source triangle, anywhere on its boundary or out of its plane.
    """
    verts = tri - tri[:, :1]
    cross = np.cross(verts[:, 1], verts[:, 2])
    area2 = np.linalg.norm(cross, axis=1)
    normal = cross / area2[:, None]
    x = points[:, None] - tri[:, 0]
    signed = _dot(normal, x)
    height = abs(signed)
    foot = x - signed[..., None] * normal
    scalar = np.zeros_like(height)
    first = np.zeros_like(foot)
    for i in range(3):
        edge = verts[:, (i + 1) % 3] - verts[:, i]
        length = np.linalg.norm(edge, axis=1)
        tangent = edge / length[:, None]
        outward = np.cross(tangent, normal)
        offset = verts[:, i] - foot
        h = _dot(offset, outward)
        start = _dot(offset, tangent)
        # On the extended source edge, all factors of the divergent log
        # vanish. The tiny floor keeps the intermediate asinh finite.
        p = np.maximum(np.hypot(h, height), 1e-100)
        for u, sign in ((start, -1), (start + length, 1)):
            r = np.hypot(u, p)
            log = np.arcsinh(u / p)
            angle = np.arctan(h * u / ((p + height) * (r + p)))
            scalar += sign * (h * log - 2 * height * angle)
            first += (sign * 0.5 * (u * r + p**2 * log))[..., None] * outward
    return scalar, first + foot * scalar[..., None]


def _nodes(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return (1 + x) / 2, w / 2


def _dynamic(tri, order):
    """Collapsed square on each triangle, normalized to unit area."""
    x, w = _nodes(order)
    u, v = np.meshgrid(x, x, indexing="ij")
    shape = np.stack((1 - u, u * (1 - v), u * v), axis=-1).reshape(-1, 3)
    weights = (2 * u * np.outer(w, w)).ravel()
    return shape @ tri, weights


def potentials(mesh, currents, points, order):
    """Return vector and divergence potentials before the material factors."""
    tri = mesh.points[mesh.triangles]
    k = currents[0].k
    out = np.stack([c.outgoing for c in currents], axis=-1)
    div = out.sum(axis=1)
    rel = tri - tri[:, :1]
    area2 = np.linalg.norm(np.cross(rel[:, 1], rel[:, 2]), axis=1)
    moment = np.einsum("tvd,tvc->tdc", rel, out)
    sample, weight = _dynamic(tri, order)
    value = (sample - tri[:, :1])[..., None] * div[:, None, None] - moment[:, None]
    value = np.concatenate(
        (value / 2, np.broadcast_to(div[:, None, None], value[:, :, :1].shape)), axis=2
    )
    value = (value * weight[None, :, None, None]).reshape(sample.size // 3, -1)
    size = max(1, 500_000 // len(value))
    result = np.empty((len(points), 4, len(currents)), complex)
    for first in range(0, len(points), size):
        sl = slice(first, first + size)
        scalar, vector = _static(tri, points[sl])
        scalar /= area2
        vector /= area2[:, None]
        result[sl, :3] = np.einsum("ptd,tc->pdc", vector, div) - np.einsum(
            "pt,tdc->pdc", scalar, moment
        )
        result[sl, 3] = 2 * (scalar @ div)
        r = cdist(points[sl], sample.reshape(-1, 3))
        # expm1(-jkR)/R with the removable limit included.
        correction = -1j * k * np.exp(-0.5j * k * r) * np.sinc(k * r / (2 * np.pi))
        result[sl] += (correction @ value).reshape(len(r), 4, -1)
    return result


def paths(arc, sides):
    """Four angular quadrants on each half of the bend, winding outward."""
    paths = []
    halves = (arc[0], arc[len(arc) // 2], arc[-1] + 1)
    for i, j in zip(halves, halves[1:]):
        for u in range(0, sides, sides // 4):
            v = u + sides // 4
            angle = np.arange(u, v + 1) % sides
            axis = sides * np.arange(i, j + 1)
            paths.extend(
                (i * sides + angle, axis + v % sides, j * sides + angle[::-1], axis[::-1] + u)
            )
    return paths


def traces(mesh, currents, paths, order=8, degree=3):
    """Return eight complex Faraday voltages and the 32 open-side voltages."""
    edges = np.vstack([np.column_stack((p[:-1], p[1:])) for p in paths])
    unique, ids = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True)
    a, b = mesh.points[unique.T]
    x, w = _nodes(order)
    # Smooth the log slope at vertices without sampling the endpoint itself.
    w *= 6 * x * (1 - x)
    x = x**2 * (3 - 2 * x)
    points = a[:, None] + x[:, None] * (b - a)[:, None]
    ends, index = np.unique([[p[0], p[-1]] for p in paths], return_inverse=True)
    data = potentials(mesh, currents, np.vstack((mesh.points[ends], points.reshape(-1, 3))), degree)
    vector = data[len(ends) :, :3].reshape(len(a), order, 3, -1)
    integral = np.einsum("eqdc,q,ed->ec", vector, w, b - a)
    directed = np.sign(edges[:, 1] - edges[:, 0])[:, None] * integral[ids.ravel()]
    start = np.cumsum([0] + [len(p) - 1 for p in paths[:-1]])
    k = currents[0].k
    factor = -1j * ETA / (4 * np.pi)
    inductive = factor * k * np.add.reduceat(directed, start, axis=0)
    scalar = data[: len(ends), 3][index.reshape(-1, 2)]
    voltage = inductive + factor / k * (scalar[:, 1] - scalar[:, 0])
    flux = inductive.reshape(-1, 4, len(currents)).sum(axis=1)
    return flux, voltage
