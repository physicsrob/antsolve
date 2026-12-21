"""Lightweight checks of the finite line experiment, requiring no surface solve."""

import unittest

import numpy as np

from .study import Samples, extract, line


class LineTest(unittest.TestCase):
    def test_port_and_symmetry(self):
        for level in (1, 2):
            port = line(20, level)
            tube = port.surface
            points = tube.frame(np.arange(tube.panels), 0.5)[0]
            np.testing.assert_allclose(points, points[::-1] * [1, -1, 1], atol=5e-15)
            np.testing.assert_allclose(tube.origin[0], [0, -0.025, 20], atol=1e-15)
            np.testing.assert_allclose(tube.frame(-1, 1.0)[0], [0, 0.025, 20], atol=5e-15)
            np.testing.assert_allclose(tube.length @ port.drive, 1)
            driven = np.flatnonzero(port.drive)
            np.testing.assert_allclose(tube.origin[driven[0]], [0, -0.02, 0], atol=5e-15)
            np.testing.assert_allclose(tube.frame(driven[-1], 1.0)[0], [0, 0.02, 0], atol=5e-15)

    def test_lossy_reciprocal_launch(self):
        # Launch a wave through a transformer with shunt leakage and series loss.
        # Use unequal complex reflections so neither open-end phase is assumed.
        gamma, zc = 0.001 + 0.158j, 410 + 1.5j

        def fixture(height, reflection):
            z = np.linspace(0, height, 101)
            backward = -reflection * np.exp(-2 * gamma * height)
            v, i = zc * (1 - backward), 1 + backward
            v, i = 2 * v, i / 2
            i += v * (0.001 + 0.0003j)
            v += i * (32 + 28j)
            current = (np.exp(-gamma * z) + backward * np.exp(gamma * z)) / v
            return Samples(height, i / v, z, current, np.zeros_like(z), np.ones_like(z))

        a = fixture(20, 0.8 - 0.2j)
        b = fixture(26, 0.3 + 0.4j)
        g, z, residual, common, condition = extract(a, b)
        np.testing.assert_allclose((g, z), (gamma, zc), rtol=1e-11)
        self.assertLess(residual, 1e-11)
        self.assertEqual(common, 0)
        self.assertTrue(np.isfinite(condition))
