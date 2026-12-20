"""Controls for the reference metal and its coupling to sampled electric fields."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...physics.offset_tube import model
from ...physics.volume.wave import sphere_rule
from .circular import AXIS, ETA, GAP, ORIGIN, Circular


class TestCircular(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tube = Circular(20, 1, 8)

    def test_schur_elimination_and_power(self):
        metal = self.tube
        control = model.Model(metal.knots, metal.knots, metal.n, metal.m, axis=AXIS, center=ORIGIN)
        expected = control.solve(GAP, axial=metal.n + 32, around=2 * metal.m + 8, order=5)[
            "prediction"
        ]
        assert_allclose(1 / (metal.v @ metal.empty), expected.z, rtol=1e-9)
        directions, weights = sphere_rule(8)
        far = metal.far(metal.empty, directions)
        assert_allclose(far, expected.field(directions), rtol=1e-8, atol=1e-12)
        feed = 0.5 * (metal.v @ metal.empty).real
        radiated = weights @ np.sum(abs(far) ** 2, axis=1) / (2 * ETA)
        assert_allclose(radiated, feed, rtol=1e-7)

    def test_spatial_dyadic_far_limit(self):
        metal = self.tube
        rng = np.random.default_rng(220)
        directions = rng.normal(size=(5, 3))
        directions /= np.linalg.norm(directions, axis=1, keepdims=True)
        radii = (500.0, 1000.0, 2000.0)
        probes = [r * np.exp(1j * metal.k * r) * metal.samples(r * directions, 6) for r in radii]
        for where in (slice(0, metal.nwire), slice(metal.nwire, None)):
            current = np.zeros(len(metal.v), complex)
            current[where] = rng.normal(size=len(current[where])) + 1j * rng.normal(
                size=len(current[where])
            )
            expected = metal.far(current, directions)
            extrapolated = (((probes[0] - 6 * probes[1] + 8 * probes[2]) / 3) @ current).reshape(
                -1, 3
            )
            self.assertLess(
                np.linalg.norm(extrapolated - expected) / np.linalg.norm(expected), 1e-8
            )


if __name__ == "__main__":
    unittest.main()
