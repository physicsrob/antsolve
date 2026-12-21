"""Prescribed point-current controls for the separate radiation integral."""

import unittest

import numpy as np

from experiments.assembly.wirecheck.mast import K
from experiments.assembly.wirecheck.tables import ETA
from . import dyad, radiation


class Angular(unittest.TestCase):
    def test_orientation_and_scaling(self):
        # At the oblique direction a unit z current projects only on p.
        pos = np.array([[0.0, 0.0, 1.0]])
        j = np.array([[0.0, 0.0, 1.0]])
        result = radiation.field(pos, j, False)
        expected = -1j * K * ETA / (4 * np.pi) * np.exp(1j * K * 2 / 3) * np.sqrt(5) / 3
        np.testing.assert_allclose(result, [expected, 0], atol=1e-12)
        power = radiation.flux(pos, j, False)
        self.assertEqual(power[2], 0.0)
        np.testing.assert_allclose(power[:2], ETA * K**2 / (24 * np.pi), rtol=1e-12)

    def test_spatial_work_equals_change_in_flux(self):
        # All fields include complex interference between the three sources.
        xyz = np.array([[0.02, 0.01, 1.0], [-0.05, 0.09, 2.2], [7.0, -0.03, 15.0]])
        d = dyad.dyadic(xyz, xyz, lookup=dyad.table())
        for seed in (741, 812):
            j = np.random.default_rng(seed).normal(size=(3, 3, 2)) @ np.array([1, 1j])
            delta = 0.5 * np.vdot(j.ravel(), d @ j.ravel()).real
            soil = radiation.flux(xyz, j, True)
            free = radiation.flux(xyz, j, False)
            self.assertGreater(soil[2], 0)
            self.assertLess(abs(soil.sum() - free.sum() - delta) / soil.sum(), 1e-7)
