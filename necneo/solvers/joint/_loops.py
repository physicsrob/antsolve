"""Static magnetic quadrature correction on a connected transmission surface.

A vertex potential phi produces a divergence-free current n x grad(phi).
Testing the curl of another loop's vector potential A against this current
gives -k^2 integral(phi n.A) by parts on the closed surface. Consequently
the static term vanishes for these pairs. Noncontractible periods lie outside
this subspace and can have a physical static coupling.
"""

import numpy as np


def _lift(surface, moments):
    # X maps vertex potentials to signed edge fluxes. Each row is a
    # difference of endpoint values, using the positive triangle's order.
    n = surface.n
    tri, local = np.nonzero(surface.mapping > 0)
    edge = surface.mapping[tri, local] - 1
    head, tail = np.empty((2, n), dtype=np.intp)
    head[edge] = surface.triangles[tri, (local + 1) % 3]
    tail[edge] = surface.triangles[tri, (local + 2) % 3]

    # L = X.T @ X. Ground one vertex to remove the constant potential.
    # The discrete static defect is C = X.T @ K(0) @ X. Its minimum
    # Frobenius lift X @ inv(L) @ C @ inv(L) @ X.T changes only loop pairs.
    graph = np.zeros_like(moments)
    graph[head, tail] = graph[tail, head] = -1
    np.fill_diagonal(
        graph, np.bincount(head, minlength=len(graph)) + np.bincount(tail, minlength=len(graph))
    )
    laplacian = graph[1:, 1:]
    right = np.linalg.solve(laplacian, moments[1:, 1:])
    result = np.linalg.solve(laplacian, right.T)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite static loop correction")
    return head, tail, np.pad((result + result.T) * 0.5, ((1, 0), (1, 0)))


def correct(surface, matrix, moments):
    """Subtract both media's identical static defects in place.

    Apply each real symmetric correction with opposite signs to K and -K.
    This preserves the Hermitian work matrix and signed reciprocity exactly.
    Only vertex-sized dense solves and edge strips are needed.
    """
    head, tail, lifted = _lift(surface, moments)
    n = len(head)
    k = matrix[:n, n:].real
    negative = matrix[n:, :n].real
    step = 128
    for i in range(0, n, step):
        a = slice(i, i + step)
        rows = lifted[head[a]] - lifted[tail[a]]
        for j in range(0, i + 1, step):
            b = slice(j, j + step)
            tile = rows[:, head[b]] - rows[:, tail[b]]
            if i == j:
                tile = tile + tile.T
            else:
                tile *= 2
                k[b, a] -= tile.T
                negative[b, a] += tile.T
            k[a, b] -= tile
            negative[a, b] += tile
