"""Angular integration, power factors and detached geometry above ground."""

from math import sqrt
import unittest

import numpy as np

from antsolve.solvers.joint import _spectrum as spectrum, metal
from antsolve.solvers.joint.round import Path


class Fresnel(unittest.TestCase):
    def test_air_and_perfect_plane(self):
        mu = np.array([0, 0.5, 1, -2j])
        r, w = spectrum.fresnel(None, mu)
        np.testing.assert_array_equal(r, np.tile([-1, 1], (4, 1)))
        np.testing.assert_array_equal(w, 0)
        r, w = spectrum.fresnel(1, mu)
        np.testing.assert_array_equal(r, 0)
        np.testing.assert_array_equal(w[:3], 1)
        np.testing.assert_array_equal(w[3], 0)

    def test_transmitted_power_and_lossless_branch(self):
        # Below the critical point a wave evanescent in air still transports
        # energy into a lossless dielectric. At and above the root it does not.
        mu = np.array([0, 1e-8, 0.2, 1, -1e-8j, -0.1j, -1.9j, -2j, -2.1j, -500j])
        for eps in (5, 13 - 0.3j, 81 - 12600j, 1 - 1e-8j):
            r, w = spectrum.fresnel(eps, mu)
            self.assertTrue(np.all(w >= 0))
            np.testing.assert_allclose(w[:4], 1 - abs(r[:4]) ** 2, atol=2e-15)
            np.testing.assert_allclose(w[4:], -2 * r[4:].imag, atol=2e-15)
            np.testing.assert_allclose(r[3, 0], -r[3, 1], atol=3e-16)
            if eps == 5:
                self.assertTrue((w[4:7] > 0).all())
                np.testing.assert_array_equal(w[7:], 0)
                np.testing.assert_array_equal(r[7], 1)

    def test_invalid_material_or_direction(self):
        for eps in (False, 0, np.nan, np.inf, 2 + 1e-15j):
            with self.assertRaises(ValueError):
                spectrum.fresnel(eps, [0.7])
        for mu in (0.5, [1.1], [1j], [-1], [np.nan], [0.1 - 0.1j]):
            with self.assertRaises(ValueError):
                spectrum.fresnel(3, mu)


class AngularGrid(unittest.TestCase):
    def test_bend_below_both_rims(self):
        path = Path((0, 0, 0.4), (1, 0, -1), first=(0, 1, 0))
        tube = path.arc(1, (1, 0, 1), 1).tube(0.1)
        low, high = spectrum._tube_bounds(tube)
        h = 0.4 - (1 - 1 / sqrt(2)) - 0.1
        self.assertAlmostEqual(low[0, 2], h)
        self.assertAlmostEqual(high[0, 2], 0.4 + 0.1 / sqrt(2))
        for shift in (-h, -2 * h):
            with self.assertRaisesRegex(ValueError, "clearance"):
                spectrum.validate((tube,), 1, None, [[0, 0, shift]], 10)
        # A radius bound around the centerline would wrongly reject this tube.
        upright = Path((0, 0, 0.005), (0, 0, 1)).line(1, 2).tube(0.01)
        spectrum.validate((upright,), 1, None, np.zeros((1, 3)), 10)

    def test_pairs_and_weights(self):
        sheet = metal.sheet([0, 0, 0.22], 0.4, 1)
        args = ((sheet,), 1, 13 - 0.3j, np.zeros((1, 3)), 10)
        count = np.zeros(2, dtype=int)
        powers = np.zeros(5)
        for batch in spectrum.batches(*args):
            mu, u, d = batch.mu, batch.u, batch.d
            self.assertLessEqual(len(mu), 256)
            self.assertEqual(mu.dtype, np.complex128)
            self.assertTrue((batch.weights > 0).all())
            self.assertTrue(np.isfinite(batch.weights).all())
            np.testing.assert_array_equal(mu[batch.opposite], mu)
            np.testing.assert_array_equal(d[batch.opposite], -d)
            np.testing.assert_array_equal(batch.weights[batch.opposite], batch.weights)
            np.testing.assert_allclose(np.linalg.norm(d, axis=1), 1, atol=2e-15, rtol=0)
            np.testing.assert_allclose(u, np.sqrt((1 - mu**2).real), atol=1e-12, rtol=1e-13)
            count[int(batch.evanescent)] += len(mu)
            if batch.evanescent:
                self.assertTrue((mu.imag < 0).all())
            else:
                self.assertEqual(count[1], 0)
                powers += (mu.real ** np.arange(5)[:, None]) @ batch.weights
        np.testing.assert_allclose(powers, 1 / np.arange(1, 6), atol=2e-13, rtol=0)
        np.testing.assert_array_equal(count, spectrum.counts(*args))
        self.assertEqual(spectrum.counts(*args, propagating_only=True), (count[0], 0))

    def test_workload_and_probe_validation_before_first_batch(self):
        sheet = metal.sheet([0, 0, 1], 0.25, 1)
        args = ((sheet,), 1, None, np.zeros((1, 3)), 10)
        for point in ([0, 0, 0], [0, 0, -0.1], [0, 0, np.inf], [1e6, 2, 1]):
            with self.assertRaises(ValueError):
                next(spectrum.batches(*args, points=[point]))
        # A near-ground probe interacts only with the source, not its own image.
        spectrum.validate(*args, points=[[0, 0, 1e-9]])
        shifts = [[0, 0, -0.874999]]
        with self.assertRaisesRegex(ValueError, "ray count"):
            next(spectrum.batches((sheet,), 1, None, shifts, 10))
        self.assertEqual(spectrum.counts((sheet,), 1, 1, shifts, 10)[1], 0)
        with self.assertRaisesRegex(ValueError, "clearance"):
            spectrum.validate((sheet,), 1, 1, [[0, 0, -0.875]], 10)
        for order in (5, 10.0, True, 25):
            with self.assertRaises(ValueError):
                spectrum.validate(*args[:4], order)

    def test_shift_invariant_span(self):
        sheet = metal.sheet((0, 0, 0.2), 0.25, 1)
        centered = spectrum.counts((sheet,), 11, None, [[0, 0, 0]], 10)
        translated = spectrum.counts((sheet,), 11, None, [[1e20, -1e20, 0]], 10)
        self.assertEqual(centered, translated)

    def test_perfect_vertical_image(self):
        # zz entry on the vertical axis, normalized by eta k^2 / (4 pi).
        # The explicit image has a regular value at this positive height.
        sheet = metal.sheet((0, 0, 0.25), 0.1, 1)
        a = 0.5  # k (z + z') at k = 1
        value = slope = 0j
        for batch in spectrum.batches((sheet,), 1, None, [[0, 0, 0]], 10):
            weight = batch.weights * (1j if batch.evanescent else 1)
            terms = weight * batch.u**2 * np.exp(-1j * a * batch.mu)
            value += terms.sum()
            slope += terms @ (-1j * batch.mu)
        image = 2j * (1 + 1j * a) * np.exp(-1j * a) / a**3
        derivative = 2j * np.exp(-1j * a) / a**2 - 3 * image / a
        np.testing.assert_allclose([value, slope], [image, derivative], rtol=2e-6)
