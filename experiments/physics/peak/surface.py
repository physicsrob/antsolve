"""Conforming quadrilateral current space on y,z>=0 of a closed cube."""

from dataclasses import dataclass, field
import itertools

import numpy as np
from scipy import sparse

# Each normal axis and endpoint denotes one complete quarter-domain face.
FACES = ((0, 0), (0, 1), (1, 1), (2, 1))
DIV = 3


def parity(component, magnetic, reflection):
    """Signs under y or z reflection. Magnetic current is an axial vector."""
    return (
        (-1 if reflection == 2 else 1)
        * (-1 if component == reflection else 1)
        * (-1 if magnetic else 1)
    )


@dataclass
class Piece:
    component: int
    ids: tuple
    matrix: sparse.csr_matrix
    dofs: np.ndarray = field(init=False)
    local: sparse.csr_matrix = field(init=False)


class Basis:
    def __init__(self, axes, p, magnetic):
        # Each edge shape has a single coefficient across both faces touching it.
        # Its signed outward fluxes sum to zero, also at physical cube edges.
        cuts = [len(x) - 1 for x in axes]
        edges = {}
        unknowns = 0
        pieces = []
        for normal, high in FACES:
            fixed = high * cuts[normal]
            directions = [i for i in range(3) if i != normal]
            maps = {component: [] for component in directions + [DIV]}

            def append(b, ijk, modes, col, val):
                sizes = [1 if i == normal else cuts[i] * (p + (b == i)) for i in range(3)]
                basis = [0 if i == normal else modes[i] + ijk[i] * (p + (b == i)) for i in range(3)]
                index = (basis[0] * sizes[1] + basis[1]) * sizes[2] + basis[2]
                maps[b].append((index, col, val))

            for cell in itertools.product(
                *(range(n) if d != normal else [fixed] for d, n in enumerate(cuts))
            ):
                h = [
                    np.diff(x)[a] if d != normal else 0 for d, (x, a) in enumerate(zip(axes, cell))
                ]
                for d, w in (directions, directions[::-1]):
                    for m in range(p):
                        modes = [0] * 3
                        modes[w] = m
                        for side in (0, 1):
                            end = np.array(cell)
                            end[d] += side
                            if d in (1, 2) and end[d] == 0 and parity(d, magnetic, d) < 0:
                                continue
                            key = (tuple(end), w, m)
                            if key in edges:
                                if edges[key] is None:
                                    raise ValueError("nonmanifold mesh")
                                j, flux = edges[key], -1.0
                                edges[key] = None
                            else:
                                j, flux = unknowns, 1.0
                                edges[key] = j
                                unknowns += 1
                            # On this panel, value = flux*(+/-1 + local Legendre1)/2.
                            modes[d] = 0
                            append(d, cell, modes, j, (side - 0.5) * flux / h[w])
                            append(DIV, cell, modes, j, flux / (h[w] * h[d]))
                            modes[d] = 1
                            append(d, cell, modes, j, 0.5 * flux / h[w])
                        # Legendre_n - Legendre_{n-2} vanishes at either end.
                        for n in range(2, p + 1):
                            for k, s in ((n, 1.0), (n - 2, -1.0)):
                                modes[d] = k
                                append(d, cell, modes, unknowns, s / h[w])
                            modes[d] = n - 1
                            append(DIV, cell, modes, unknowns, 2 * (2 * n - 1) / (h[w] * h[d]))
                            unknowns += 1
            for component, entries in maps.items():
                ids = tuple(
                    np.array([-2 + high])
                    if i == normal
                    else np.arange(n * (p + 1)).reshape(n, p + 1)[:, : p + (i == component)].ravel()
                    for i, n in enumerate(cuts)
                )
                rows, cols, vals = zip(*entries)
                mat = sparse.coo_matrix(
                    (vals, (rows, cols)), shape=(int(np.prod([len(b) for b in ids])), unknowns)
                ).tocsr()
                pieces.append(Piece(component, ids, mat))
        for (end, w, m), col in edges.items():
            if col is not None and end[1] and end[2]:
                raise ValueError("open edge")
        for g in pieces:
            g.matrix.resize((g.matrix.shape[0], unknowns))
            g.dofs = np.unique(g.matrix.indices)
            g.local = g.matrix[:, g.dofs]
        self.pieces = pieces
        self.n = unknowns


def mesh(nx, ny, nz, *, gap=0.01):
    """Cluster cells around x=gap, y=0 and z=0,0.5."""

    def graded(length, n, scale):
        u = np.arange(n + 1) / n
        h = 1.1 * length
        q = np.exp(u * np.log((1 + length / scale) / (1 - length / h)))
        return (q - 1) / (1 / scale + q / h)

    return (
        gap + graded(1.0, nx, 0.035),
        graded(0.5, ny, 0.01),
        0.25 * (1 - np.cos(np.pi * np.arange(nz + 1) / nz)),
    )
