"""Independent port gain and phase errors leave the product comparison unchanged."""

import unittest

import numpy as np

from .launch import distance, gains


class Launch(unittest.TestCase):
    def test_arbitrary_reference_planes_cancel(self):
        rng = np.random.default_rng(10)

        def samples(shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        h = samples((7, 3, 3))
        other = samples(h.shape)
        altered = samples((7, 3, 1)) * h * samples((7, 1, 3))
        self.assertEqual(distance(h, altered).shape, (7, 9))
        np.testing.assert_allclose(distance(h, altered), 0, atol=5e-16)
        np.testing.assert_allclose(distance(h, other), distance(altered, other), atol=1e-15)
        self.assertGreater(distance(h, other).mean(), 0.25)

    def test_gain_recovery_and_floor(self):
        a = np.array([[[1.0, 2j], [2j, 1.0]]])
        r, s = 0.99 + 0.02j, 1.03 - 0.01j
        injected = np.array([[[r * s, r], [s, 1.0]]])
        np.testing.assert_allclose(gains(a * injected), injected)
        with self.assertRaises(ValueError):
            gains(a * 0)
        with self.assertRaises(ValueError):
            distance(a, a * 0)

    def test_worst_possible_product_contrast(self):
        x = np.eye(2)[None]
        y = x[:, ::-1, :]
        np.testing.assert_allclose(distance(x, y), 1)
