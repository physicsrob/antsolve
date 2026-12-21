"""Check interpolated source moments against physical ring samples."""

import unittest

import numpy as np

from experiments.bends import fields, surface
from experiments.assembly.wirecheck.mast import Mast, K
from experiments.assembly.wirecheck.system import Doublet
from . import projection


class Currents(unittest.TestCase):
    def compare(self, c, mapping, actual):
        p, j = actual
        d = np.array(
            [
                [0.0, 0.0, 0.0],
                [0.6, -0.2, 0.3],
                # Downward evanescent modes use -mu, mu = -j x, so
                # exp(+j k d.z * z) decays for positive source heights.
                [0.3, 0.5, 0.7j],
                [2.3, -0.4, 2j],
                [6.1, 3.2, 6j],
                [20.0, 0.0, 19.9j],
            ]
        )
        expected = np.exp(1j * K * (d @ p.T)) @ j
        f = np.exp(1j * K * (d @ mapping.xyz.T))
        got = f @ mapping.points(c)
        error = np.linalg.norm(got - expected, axis=1) / np.linalg.norm(expected, axis=1)
        self.assertLess(error.max(), 1e-7)
        for index in (0, 1, 2):
            test = np.zeros((len(f), len(mapping.xyz), 3), complex)
            test[:, :, index] = f
            result = c @ mapping.test(test.reshape(len(f), -1).T)
            np.testing.assert_allclose(result, got[:, index], rtol=1e-9, atol=1e-11)

    def test_support(self):
        rod = Mast(64, 3)
        mapping = projection.rod_map(rod)
        c = np.random.default_rng(281).normal(size=(mapping.n, 2)) @ np.array([1, 1j])
        self.compare(c, mapping, rod.elements(c, projection.GAP, extra=24))

    def test_doublet(self):
        wire = Doublet(level=2)
        t = wire.tube
        m = wire.angular
        mapping = projection.wire_map(wire)
        c = np.random.default_rng(291).normal(size=(mapping.n, 2)) @ np.array([1, 1j])
        cols = (surface._maps(t, m, True)[0] @ c).reshape(t.n, -1)
        n = 2 * m + 1
        sol = surface.Solution(
            t,
            cols[:, : 2 * n].reshape(-1, 2, n),
            cols[:, 2 * n : 3 * n] / t.a,
            None,
            1 + 0j,
            len(c),
            0.0,
            cols[:, -1],
        )
        self.compare(c, mapping, fields.elements(sol, order=12, around=14))
        other = projection.wire_map(Doublet(level=3))
        np.testing.assert_allclose(other.xyz, mapping.xyz, atol=1e-13, rtol=0)
