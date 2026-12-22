"""Integrate disjoint loop pairs without the solver's Green function or panel rules."""

import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm

from antsolve.solvers.joint import solid
from antsolve.solvers.joint.types import ETA
from ...field.wall.loops import loops

WAVES = (1e-3, 0.2, 2.5)
EPS = 4 - 0.2j


def direct(body, left, right, order):
    # All pairs have positive separation. Both forms use the raw kernels
    # and a tensor product of four independent Gauss rules.
    node, weight = np.polynomial.legendre.leggauss(order)
    a, b = np.meshgrid((1 + node) / 2, (1 + node) / 2, indexing="ij")
    w = (np.outer(weight, weight) * a / 4).ravel()
    hats = np.stack([1 - a, a * (1 - b), a * b], axis=-1).reshape(-1, 3)
    points = hats @ body.xyz
    tri = body.triangles
    edge = body.xyz[:, [2, 0, 1]] - body.xyz[:, [1, 2, 0]]
    n = np.cross(edge[:, 1], edge[:, 2])
    weak = np.zeros((len(WAVES), len(body.points), len(body.points)), complex)
    bare = np.zeros_like(weak)
    tests = np.flatnonzero(np.isin(tri, left).any(axis=1))
    sources = np.flatnonzero(np.isin(tri, right).any(axis=1))
    for i in tests:
        for j in sources:
            d = points[i, :, None, :] - points[j, None, :, :]
            r = norm(d, axis=-1)
            assert np.min(r) > 0.39
            scale = np.outer(w, w) / r
            # Element area times the curl of a hat is minus its opposite
            # cyclic edge divided by two. A Gauss square contributes twice
            # the triangle area and the factor a already included in w.
            projected = edge[j] @ n[i]
            cross = np.cross(edge[j, None, :, :], edge[i, :, None, :])
            for index, k in enumerate(WAVES):
                value = np.zeros_like(weak[0, :3, :3])
                gradient = np.zeros(3, complex)
                for wave in (k, k * np.sqrt(EPS)):
                    z = -1j * wave * r
                    g = scale * np.exp(z)
                    value += wave**2 * np.outer(g.sum(axis=1) @ hats, projected)
                    gradient += ((z - 1) * g / r**2).ravel() @ d.reshape(-1, 3)
                weak[index][np.ix_(tri[i], tri[j])] += value
                bare[index][np.ix_(tri[i], tri[j])] += cross @ gradient
    return [array[:, left][:, :, right] * (ETA / (4 * np.pi)) for array in (weak, bare)]


def measure():
    body = solid.box((0, 0, 0), (1.2, 0.7, 0.5), (3, 2, 2))
    x = body.points[:, 0]
    left, right = np.flatnonzero(x == x.min()), np.flatnonzero(x == x.max())
    v = loops(body)
    first, _ = direct(body, left, right, 8)
    accurate, bare = direct(body, left, right, 12)
    for i, k in enumerate(WAVES):
        ref = accurate[i]
        row = dict(
            k=k,
            norm=norm(ref),
            direct_curl=norm(bare[i] - ref) / norm(ref),
            weak_order=norm(first[i] - ref) / norm(ref),
        )
        for key, enabled in (("raw", False), ("corrected", True)):
            operator = solid.matrix(body, k, EPS, loop_correction=enabled)
            predicted = v[:, left].T @ operator[: body.n, body.n :] @ v[:, right]
            row[key] = norm(predicted - ref) / norm(ref)
        yield row


if __name__ == "__main__":
    data = json.dumps(list(measure()), allow_nan=False, indent=2)
    print(data)
    Path(__file__).with_name("direct.json").write_text(data + "\n")
