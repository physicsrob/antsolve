"""Small fresh solves supplementing the standard-library evidence replay."""

import unittest
from dataclasses import replace

import numpy as np
from scipy import linalg

from .control import air, uniform
from .variational import Mesh, Sleeve, bounds, calibrated


class TestTransition(unittest.TestCase):
    def setUp(self):
        self.left = Sleeve(-np.inf, 0, 2.5, 2.3)
        self.knots = np.array([-1, -0.125, 0, 0.125, 1])
        self.mesh = Mesh.build(self.knots, [self.left], cuts=3, far=8)

    def test_cubic_trace_on_piecewise_linear_currents(self):
        z = self.mesh.z
        nodes = np.r_[(z[:-1, None] + np.diff(z)[:, None] * np.arange(3) / 3).ravel(), z[-1]]
        trace = np.column_stack(
            [np.interp(nodes, self.knots, v) for v in np.eye(len(self.knots))[1:-1]]
        )
        plain = bounds(self.mesh, [self.left])
        cubic = bounds(self.mesh, [self.left], trace=trace)
        for a, b in ((plain.lower, cubic.lower), (plain.upper, cubic.upper)):
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-12)

    def test_normal_flux_and_harmonic_order(self):
        for m in (0, 2):
            slab = replace(self.left, end=np.inf)
            exact = uniform(0.125, m, slab.outer, slab.epsilon)
            for layer, energy in zip(([], [slab]), exact, strict=True):
                result = bounds(self.mesh, layer, degree=2, mode=m)
                self.assertLess(result.lower[1, 1], energy)
                self.assertGreater(result.upper[1, 1], energy)
                self.assertGreater(linalg.eigvalsh(result.upper - result.lower)[0], 0)
            left = bounds(self.mesh, [self.left], degree=2, mode=m)
            right = bounds(self.mesh, [replace(slab, start=0)], degree=2, mode=m)
            np.testing.assert_allclose(left.lower, right.lower[::-1, ::-1], atol=1e-11)
            np.testing.assert_allclose(left.upper, right.upper[::-1, ::-1], atol=1e-11)

    def test_combined_operator(self):
        bare = air(self.knots)
        empty = bounds(self.mesh, [])
        loaded = bounds(self.mesh, [self.left])
        reference, _ = calibrated(bare, empty, empty)
        np.testing.assert_array_equal(reference, bare)
        operator, error = calibrated(bare, empty, loaded)
        ratio = linalg.eigvalsh(operator, bare)
        self.assertGreaterEqual(ratio[0], 1 / self.left.epsilon)
        self.assertLessEqual(ratio[-1], 1.0)
        self.assertLess(error, 0.02)
        with self.assertRaisesRegex(ArithmeticError, "bare operator"):
            calibrated(bare / 2, empty, loaded)

    def test_unresolved_edges(self):
        with self.assertRaisesRegex(ValueError, "overlapping"):
            bounds(self.mesh, [self.left, self.left])
        with self.assertRaisesRegex(ValueError, "missing mesh"):
            bounds(self.mesh, [replace(self.left, end=0.013)])
        with self.assertRaisesRegex(ValueError, "insufficient"):
            bounds(self.mesh, [self.left], degree=3, order=4)
