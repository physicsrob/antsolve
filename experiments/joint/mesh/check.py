"""Compare the separating axes with a barycentric feasibility calculation.

If a point belongs to both triangles it has two sets of nonnegative
barycentric coordinates, each summing to one. The same point in space
supplies two or three more equations. Enumerate the basic solutions of
this small linear system, independently of normals or edge products.
"""

from itertools import combinations

import numpy as np

from antsolve.solvers.joint import mesh


def feasible(a, b, dimension, shared):
    count = len(a)
    m = dimension + 2
    matrix = np.zeros((count, m, 6))
    matrix[:, :dimension] = np.concatenate((a, -b), axis=1).transpose(0, 2, 1)[:, :dimension]
    matrix[:, dimension, :3] = matrix[:, dimension + 1, 3:] = 1
    rhs = np.r_[np.zeros(dimension), 1.0, 1.0]
    expected = np.zeros(count, bool)
    for basis in combinations(range(6), m):
        if shared and 0 in basis and 3 in basis:
            # These two columns represent the same point. A nontrivial
            # intersection has an extremum on at least one opposite edge.
            continue
        system = matrix[:, :, basis]
        if np.min(abs(np.linalg.det(system))) < 1e-14:
            raise ArithmeticError("ill-conditioned random control")
        x = np.linalg.solve(system, rhs)
        possible = (x >= -1e-9).all(axis=-1)
        if shared:
            for pole in (0, 3):
                if pole in basis:
                    possible &= x[:, basis.index(pole)] < 1 - 1e-8
        expected |= possible
    return expected


def main():
    rng = np.random.default_rng(2331)
    for dim in (2, 3):
        for pole in (False, True):
            a, b = rng.normal(size=(2, 2048, 3, 3))
            if dim == 2:
                a[:, :, 2] = b[:, :, 2] = 0
            shared = None
            if pole:
                b[:, 0] = a[:, 0]
                shared = np.zeros((len(a), 3, 3), bool)
                shared[:, 0, 0] = True
            got = mesh._crossings(a, b, 1e-13, shared=shared)
            expected = feasible(a, b, dim, pole)
            np.testing.assert_array_equal(got, expected)
            print(f"{dim}D, common vertex {pole!s:5}, {got.sum()} / {len(a)} intersections")


if __name__ == "__main__":
    main()
