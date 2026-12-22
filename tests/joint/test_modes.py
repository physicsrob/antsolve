"""Projection of signed edge fluxes on a fixed polygonal conductor."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from antsolve.solvers.joint.modes import projection
from antsolve.solvers.joint.tube import dipole
from tests.joint.fixtures import tile


def example(n, end=(0, 0, 0.5)):
    return dipole((0, 0, 0), end, 0.001, 0.02, around=n).surface


class WireModes(unittest.TestCase):
    def test_low_pass_filter_on_each_oriented_flux(self):
        # Check both sine and cosine, including the edge wrapping through
        # zero azimuth. The global ordering reverses signs at this seam.
        for n in (7, 8):
            tube = example(n, (0.1, -0.2, 0.35))
            labels = tube.mapping.reshape(-1, n, 6)
            x = np.random.default_rng(736).normal(size=tube.n)

            def flux(values):
                return np.sign(labels) * values[abs(labels) - 1]

            for order in (0, 1, 2):
                with self.subTest(around=n, order=order):
                    p = projection(tube, np.int64(n), np.int64(order))
                    self.assertEqual(p.device.type, "cpu")
                    self.assertEqual(p.dtype, torch.float64)
                    self.assertEqual(p.shape, (tube.n, tube.n // n * (2 * order + 1)))
                    p = p.numpy()
                    np.testing.assert_allclose(p.T @ p, np.eye(p.shape[1]), rtol=0, atol=2e-15)
                    spectrum = np.fft.rfft(flux(x), axis=1)
                    spectrum[:, order + 1 :] = 0
                    expected = np.fft.irfft(spectrum, n=n, axis=1)
                    actual = flux(p @ (p.T @ x))
                    np.testing.assert_allclose(actual, expected, atol=3e-15, rtol=0)

    def test_mean_keeps_hoop_currents(self):
        # A uniform 1 A/m circulation on one band has zero charge. Its
        # fluxes cross both axial edges and diagonals, with zero axial flow.
        n = 8
        tube = example(n)
        tri = tube.xyz
        normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        current = np.cross([0.0, 0.0, 1.0], normal)
        current[np.arange(len(tri)) // (2 * n) != 10] = 0
        edge = np.roll(tri, -2, axis=1) - np.roll(tri, -1, axis=1)
        outgoing = np.sum(current[:, None, :] * np.cross(edge, normal[:, None, :]), axis=2)
        np.testing.assert_allclose(outgoing.sum(axis=1), 0, atol=1e-17)
        labels = tube.mapping
        x = np.zeros(tube.n)
        active = labels > 0
        x[labels[active] - 1] = outgoing[active]
        self.assertGreater(np.linalg.norm(x), 1e-3)
        p = projection(tube, n, 0).numpy()
        lifted = p @ (p.T @ x)
        np.testing.assert_allclose(
            np.sign(labels) * lifted[abs(labels) - 1], outgoing, atol=2e-17, rtol=0
        )

    def test_maximum_order_is_identity(self):
        for n in (3, 4, 7, 8):
            tube = example(n)
            p = projection(tube, n, n // 2)
            np.testing.assert_array_equal(p.numpy(), np.eye(tube.n))

    def test_invalid_restrictions(self):
        tube = example(8)
        for n, m in [(8, -1), (8, 5), (8, 1.0), (8, False), (3, 1), (4, 2), (8.0, 0), (True, 0)]:
            with self.subTest(around=n, order=m), self.assertRaises(ValueError):
                projection(tube, n, m)
        with self.assertRaises(ValueError):
            projection(tile(), 4, 1)
        changed = tube.points.copy()
        changed[2, 0] += 1e-5
        with self.assertRaisesRegex(ValueError, "regular"):
            projection(replace(tube, points=changed), 8, 1)
