from unittest import TestCase

import numpy as np

from .interpolate import Region, SIDE, CENTER, air_targets


class Translation(TestCase):
    def test_reciprocity(self):
        reg = Region(7)
        mapping = reg.maps(4, center=(-0.074, 0.025, 0.155))
        rng = np.random.default_rng(15)
        e = rng.normal(size=(343, 3)) + 1j * rng.normal(size=(343, 3))
        j = rng.normal(size=(64, 3)) + 1j * rng.normal(size=(64, 3))
        error = (mapping.apply(e) * j).sum() - e.ravel() @ mapping.transpose(j)
        self.assertLess(abs(error), 1e-12)

    def test_polynomial(self):
        reg = Region(6)
        x, y, z = (reg.points - CENTER).T
        s = SIDE
        # E·E differs from |E|² even before translation.
        e = np.stack([1 + 2j * x, 3 * y, (1 - 4 * z) ** 2], axis=1)
        integral, sx, sy, sz = air_targets(reg, e) / s**3
        self.assertAlmostEqual(integral, 2 + (5 + 96) * s**2 / 12 + 256 * s**4 / 80)
        self.assertAlmostEqual(sx, 4j)
        self.assertAlmostEqual(sy, 0)
        self.assertAlmostEqual(sz, -16 * (1 + 4 * s**2))
        mapping = reg.maps(9)
        np.testing.assert_allclose(mapping.apply(e, axis=0)[:, 0], 2j, atol=1e-12)
        np.testing.assert_allclose(mapping.apply(e).mean(0), [1, 0, 1 + 4 * s**2 / 3], atol=1e-13)

    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):
            Region(8).maps(5, center=(-0.05, 0.025, 0.155))
