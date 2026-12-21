"""Check the antenna geometry and recover known incident and reflected waves."""

import unittest
from math import pi

import numpy as np

from .check import number, predictions
from .model import BRIDGE_RADIUS, SPACING, STATIONS, TRIALS, WAVELENGTH, port, solve, waves


class ModelTests(unittest.TestCase):
    def test_standing_wave_from_public_solver(self):
        """Recompute one coarse-grid control near the first resonance."""
        expected = predictions()[1.5, "axial"]
        actual = solve(1.5, TRIALS["axial"])
        for name in ("gamma", "near", "far"):
            self.assertLess(abs(number(actual, name) - number(expected, name)), 1e-6)
        self.assertLess(actual["fit_error"], 0.02)
        self.assertLess(abs(actual["radiated_W"] / actual["accepted_W"] - 1), 0.001)

    def test_geometry(self):
        for phase in STATIONS[::4]:
            for label, trial in TRIALS.items():
                with self.subTest(phase=phase, trial=label):
                    p = port(phase, trial)
                    t = p.surface
                    reach = phase * WAVELENGTH / (2 * pi)
                    start = t.origin[0]
                    finish = t.origin[-1] + t.length[-1] * t.tangent[-1]
                    np.testing.assert_allclose(
                        [start, finish], [[-reach, 0, 0], [reach, 0, 0]], atol=1e-12
                    )
                    for sign in (1, -1):
                        ix = (t.tangent[:, 2] == sign) & ~t.curvature.any(axis=1)
                        np.testing.assert_allclose(t.origin[ix, 0], sign * SPACING / 2, atol=1e-12)
                        self.assertAlmostEqual(
                            t.length[ix].sum(), trial.depth - BRIDGE_RADIUS - trial.turn
                        )
                    drive = p.drive != 0
                    self.assertAlmostEqual(t.length @ p.drive, 1)
                    width = SPACING - 2 * BRIDGE_RADIUS
                    self.assertAlmostEqual(
                        t.length[drive].sum(), width / 2 if trial.center_only else width
                    )
                    np.testing.assert_allclose(t.origin[drive, 2], -trial.depth, atol=1e-12)

    def test_reflection(self):
        s = np.linspace(0.05, 0.45, 37)
        k = 17.5
        gamma = 0.3 - 0.4j
        a0 = -0.5 + 0.2j
        i = a0 * (np.exp(1j * k * s) - gamma * np.exp(-1j * k * s))
        for delta in (-0.01, 0.0, 0.01):
            a, b, error = waves(k, s - delta, i)
            self.assertAlmostEqual(-b / a, gamma * np.exp(-2j * k * delta))
            self.assertLess(error, 1e-13)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            waves(k, np.zeros_like(s), i)
