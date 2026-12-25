"""Case and normalization checks for the roof coax example without a solve."""

import unittest
from math import sqrt

import numpy as np
import torch

from antsolve.solvers._conventions import ETA, K_PER_HZ
from examples import roof_coax as example


class CoaxExampleTest(unittest.TestCase):
    def test_case(self):
        left, right = (example.geometry(r, shield_axial=25) for r in (-1, 1))
        for roof in (left, right):
            self.assertEqual(len(roof.ports), 3)
            self.assertTrue(all(p.surface is roof.surface for p in roof.ports))
            self.assertAlmostEqual(example.electrical_length(roof),
                                   K_PER_HZ * 435e6 * sqrt(2.1) * roof.tem_length)
            self.assertAlmostEqual(example.electrical_length(roof, 420e6),
                                   K_PER_HZ * 420e6 * sqrt(2.1) * roof.tem_length)
            rings = list(example.shield_rings(roof))
            np.testing.assert_allclose(roof.shield.centers[rings],
                                       [[0.045, 0, -0.012], [0.045, 0, -0.042]])
            np.testing.assert_array_equal(roof.shield.tangents[rings], [[0, 0, -1]] * 2)
        self.assertLess(left.shield.centers[:, 0].min(), 0)
        self.assertGreater(right.shield.centers[:, 0].max(), 0.10)

    def test_realized_gain(self):
        class State:
            def far_field(self, directions):
                np.testing.assert_array_equal(directions, [[1, 0, 0]])
                return torch.tensor([[0, 1j, 2]], dtype=torch.complex128)

        gain = example.realized_gain(State(), [[1, 0, 0]])
        self.assertAlmostEqual(gain.item(), 4 * np.pi * 5 * 400 / (2 * ETA))
