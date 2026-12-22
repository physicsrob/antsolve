"""Independent port gain and phase errors leave the product comparison unchanged."""

import unittest

import numpy as np

from .connections import changes, load_bound
from .launch import distance, gains


class Launch(unittest.TestCase):
    def test_perfect_through_path_attains_load_bound(self):
        # First connect the analyzer directly across a lossless matched
        # line. Then connect it to an isolated port and terminate the line.
        rho = np.array([0.0, -0.8j, 0.2 + 0.3j])
        g = np.zeros((3, 2, 1), complex)
        t = np.zeros_like(g)
        t[:, 0, 0] = 1j
        g[:, 1, 0] = -rho
        np.testing.assert_allclose(load_bound(g, t)[:, 0], abs(rho))
        g[-1, 0, 0] = 0.01
        with self.assertRaises(ValueError):
            load_bound(g, t)

    def test_passive_network_never_excludes_actual_loads(self):
        rng = np.random.default_rng(542)
        s = rng.normal(size=(120, 3, 3)) + 1j * rng.normal(size=(120, 3, 3))
        s += s.transpose(0, 2, 1)
        s /= np.linalg.svd(s, compute_uv=False)[:, :1, None]
        loads = rng.random((len(s), 2)) * np.exp(2j * np.pi * rng.random((len(s), 2)))
        g = np.empty_like(loads)
        t = np.empty_like(loads)
        for j, (connected, spare) in enumerate(((1, 2), (2, 1))):
            rho = loads[:, j]
            a = rho * s[:, spare, 0] / (1 - rho * s[:, spare, spare])
            g[:, j] = s[:, 0, 0] + a * s[:, 0, spare]
            t[:, j] = s[:, connected, 0] + a * s[:, connected, spare]
        bound = load_bound(g[..., None], t[..., None])[:, 0]
        self.assertTrue(np.all(bound <= abs(loads).max(axis=1) + 1e-13))
        self.assertGreater(bound.max(), 0.3)

    def test_only_change_the_other_connection(self):
        # The two ends have different reflections even on an ideal fixture.
        # Complex distance must also see a change of phase at fixed magnitude.
        g = np.broadcast_to(np.arange(1, 7), (2, 3, 6)).astype(complex)
        g[1, 1, 0] = 1j
        g[1, 2, 0] = -1j
        g[1, 0, 4] = 4
        np.testing.assert_array_equal(changes(g), [[0] * 6, [2, 0, 0, 0, 1, 0]])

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
