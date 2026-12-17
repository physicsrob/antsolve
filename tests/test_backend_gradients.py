"""Regression checks for geometry gradients on a fixed-mesh Yagi."""

import unittest
import numpy as np

from compatibility.gradient_check import INITIAL, TUNED, check_gradients, from_deck


class FixedTopologyTests(unittest.TestCase):
    def test_five_geometry_derivatives(self):
        value, gradient, estimates = check_gradients()
        self.assertAlmostEqual(value, from_deck(INITIAL), places=9)
        for estimate in estimates:
            np.testing.assert_allclose(gradient, estimate, rtol=2e-4, atol=2e-4)

    def test_earlier_yagi_improves_with_legacy_defaults(self):
        # PyNEC baselines in benchmarks/results/optimization.csv. The
        # historical constants can move the objectives by a few mdB.
        self.assertAlmostEqual(from_deck(INITIAL), 6.9541, delta=0.01)
        self.assertAlmostEqual(from_deck(TUNED), 9.0321, delta=0.01)
