"""TEM impedance of the actual pair of concentric regular polygons."""

from functools import cache
from math import pi, tan

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from antsolve.solvers.joint.types import ETA


@cache
def impedance(n, ratio, m=64):
    """Solve Laplace's equation between the two faces of a symmetry wedge.

    Scale by the inner apothem. Radial sides of this wedge have Neumann
    conditions and lie along the facet normal and the corner ray.
    """
    p = np.stack(
        np.meshgrid(np.linspace(1, ratio, 2 * m + 1), np.linspace(0, 1, m + 1), indexing="ij"),
        axis=2,
    ).reshape(-1, 2)
    p[:, 1] *= p[:, 0] * tan(pi / n)
    ix = np.arange(len(p)).reshape(2 * m + 1, m + 1)
    cells = ix[:-1, :-1].ravel()[:, None] + [0, m + 1, m + 2, 1]
    tri = cells[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    edge = p[tri[:, [1, 2, 0]]] - p[tri[:, [2, 0, 1]]]
    twice = np.abs(edge[:, 0, 0] * edge[:, 1, 1] - edge[:, 1, 0] * edge[:, 0, 1])
    local = (edge @ edge.transpose(0, 2, 1)) / (2 * twice[:, None, None])
    nodes = np.repeat(tri, 3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel()
    a = coo_matrix((local.ravel(), nodes), shape=(len(p), len(p))).tocsr()
    v = np.zeros(len(p))
    v[ix[0]] = 1
    inner = ix[1:-1].ravel()
    v[inner] = spsolve(a[inner][:, inner], -(a @ v)[inner])
    shape = v @ a @ v * (2 * n)
    return ETA / shape
