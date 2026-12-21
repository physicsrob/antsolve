"""Independent checks on Coulomb moments between disjoint circular paths."""

from math import pi
import unittest

import numpy as np

from necneo.solvers.joint import _shell_pair, round
from tests.joint.test_shell import X, Y, Z, panel


def cartesian(target, source, a, b, offset, i, j):
    """Sample both surface coordinates and both unit normals explicitly."""
    x, u, t = panel(target, i, a)
    y, v, s = panel(source, j, b)
    d = (x + offset)[:, None] - y
    r2 = np.einsum("ijk,ijk->ij", d, d)
    value = 1 / (4 * pi * np.sqrt(r2))
    gradient = (-value / r2)[..., None] * d
    slopes = [
        *gradient.transpose(2, 0, 1),
        np.einsum("ijk,ik->ij", gradient, u),
        -np.einsum("ijk,jk->ij", gradient, v),
    ]
    return np.stack([t.T @ field @ s for field in (value, *slopes)])


class ShellPair(unittest.TestCase):
    def test_cartesian_with_bend(self):
        target = round.Path(-0.01 * X, X, 3 * Y + 4 * Z).arc(0.012, Y, 2).tube(0.001, m=2)
        source = round.Path(0 * X, Z, X - Y).line(0.015, 2).tube(0.002, m=1)
        a, b = 0.003, source.a
        shift = np.array([0.025, -0.012, 0.018])
        value = _shell_pair.gram(target, source, a, b, shift)
        slopes = _shell_pair.gram(target, source, a, b, shift, derivative=True)
        self.assertEqual(value.shape, (12, 8))
        self.assertEqual(slopes.shape, (5, 12, 8))
        for out in (value, slopes):
            self.assertEqual(out.dtype, np.float64)
            self.assertTrue(out.flags.c_contiguous)
        combined = np.stack([value, *slopes])
        for i, j in ((0, 1), (1, 0)):
            direct = cartesian(target, source, a, b, shift, i, j)
            block = combined[:, 6 * i : 6 * (i + 1), 4 * j : 4 * (j + 1)]
            error = np.max(abs(block - direct), axis=(1, 2)) / np.max(abs(direct), axis=(1, 2))
            self.assertLess(error.max(), 2e-9)
