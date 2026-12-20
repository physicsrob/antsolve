"""Compare disjoint strong dyads with weak quadrature and test the FFT ordering."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...physics.volume.vie import Cube, _dyads
from .green import Pair, separated, tent


class TestGreen(unittest.TestCase):
    def test_tent(self):
        x, w = tent(6)
        for i in range(12):
            self.assertAlmostEqual(w @ x**i, 0 if i % 2 else 2 / ((i + 1) * (i + 2)))
        with self.assertRaises(ValueError):
            separated(np.array([[1.0, 0, 0]]), 0.1, 4)

    def test_compare_weak_dyads(self):
        d = np.array([[0.0, 0, 3], [1.7, 0.25, 4.3], [2.8, 2.4, 1.2], [0, 0, 5.0]])
        q = 0.08
        matrix, slope = separated(d, q, 9)
        assert_allclose(matrix, _dyads(d, q, 10), rtol=1e-10, atol=2e-13)
        h = np.array([1e-5, 0, 0])
        approx = (_dyads(d + h, q, 10) - _dyads(d - h, q, 10)) / (2 * h[0])
        assert_allclose(slope, approx, rtol=1e-7, atol=5e-12)

    def test_translated_pairs(self):
        cube = Cube(3, 0.08, 6.28)
        ctr = np.array([[0.017, 0.023, 0.16], [0.021, -0.047, 0.05]])
        pair = Pair(cube, ctr)
        rng = np.random.default_rng(23)
        x, y = (
            rng.standard_normal((2, 27, 3)) + 1j * rng.standard_normal((2, 27, 3)) for _ in range(2)
        )
        assert_allclose(pair.apply(x, omit=True), [cube.apply(t) for t in x], atol=1e-13)
        for slope in (True, False):
            a, b = pair.apply(x, slope=slope), pair.apply(y, slope=slope)
            assert_allclose(np.sum(a * y), np.sum(b * x), rtol=2e-13)
        h = 1e-6
        delta = np.array([[0.0, 0, 0], [h, 0, 0]])
        diff = (Pair(cube, ctr + delta).apply(x) - Pair(cube, ctr - delta).apply(x)) / (2 * h)
        assert_allclose(pair.apply(x, slope=True), diff, rtol=3e-8, atol=2e-9)

    def test_indexing_and_reversal(self):
        cube = Cube(3, 0.08, 6.28)
        ctr = np.array([[0.025, 0.04, 0.14], [0.05, -0.002, -0.02]])
        pair = Pair(cube, ctr, 7)
        for idx in (0, 1):
            sources = np.zeros((2, 27, 3), complex)
            sources[idx, 4] = [1.0, 0.5 - 1j, 2.2j]
            dest = 1 - idx
            d = (ctr[dest] - ctr[idx] + cube.points - cube.points[4]) / cube.h
            matrix = _dyads(abs(d), cube.k * cube.h, 8)
            signs = np.where(d < 0, -1, 1)
            expect = signs * np.einsum("nij,nj->ni", matrix, signs * sources[idx, 4])
            assert_allclose(pair.apply(sources)[dest], expect, rtol=1e-9, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
