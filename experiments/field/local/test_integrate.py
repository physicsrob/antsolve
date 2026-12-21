"""Check the integration rules against an analytically integrable seam."""

import unittest

import numpy as np

from .integrate import measure, profile
from .modal import gauss
from .sampling import correction
from .trace import basis


class LogTrace:
    a = 0.001
    m = 1
    cuts = np.array([-0.42, 0.0, 0.42, 0.84])
    lengths = np.diff(cuts)
    log_amplitudes = np.zeros((4, 3), complex)
    log_amplitudes[:, 2] = 0.02 + 0.01j
    constant = -0.013 + 0.005j
    slope = 0.46 - 0.07j

    @property
    def leg(self):
        return self

    def predict_hoop_slope(self, panels):
        return np.tile([0, self.slope, 0], (len(panels), 1))

    def evaluate(self, z, phi, *, finite_part=False):
        half = self.lengths[1] / 2
        d = np.minimum(z, 2 * half - z)
        logarithm = np.zeros_like(z) if finite_part else np.log(8 * self.a / d)
        axial = self.constant + logarithm[:, None] * (basis(phi, self.m) @ self.log_amplitudes[1])
        hoop = self.slope * (z[:, None] - half) * np.cos(phi)
        return np.stack((axial, hoop), axis=-1)


class Integration(unittest.TestCase):
    def test_known_surface_norms(self):
        trace = LogTrace()
        half = trace.lengths[1] / 2

        def axial(d):
            shape = 1 + (1 + np.log(8 * trace.a / d)) ** 2
            return abs(trace.constant) ** 2 + 0.5 * abs(trace.log_amplitudes[1, 2]) ** 2 * shape

        hoop = abs(trace.slope) ** 2 * half**2 / 6
        for sub, n, tolerance in ((True, 24, 1e-12), (False, 40, 1e-6)):
            z, p, core, err = measure(trace, np.array([1]), subtract=sub, n=n)
            self.assertLess(abs(z[0] / axial(half) - 1), tolerance)
            self.assertLess(abs(p[0] / hoop - 1), tolerance)
            self.assertLess(err[0], 1e-26)
            if sub:
                self.assertLess(abs(core[0] * half / (trace.a * axial(trace.a)) - 1), tolerance)

    def test_quadrature_weighted_profile(self):
        coarse, fine = profile(64), profile(128)
        self.assertTrue(np.all(fine > 0) and np.all(np.diff(fine) < 0))
        np.testing.assert_allclose(coarse, fine, rtol=2e-6, atol=0)

    def test_correction_removes_sampled_fraction_and_finite_panel_tail(self):
        # Integrate the rings directly on uniform angles. At large t the
        # static mean profile is pi/t * (1 - 1/t² + ...), with all other
        # harmonics O(t^-3). Use this expansion only for the discarded tail.
        angle = np.arange(64) * 2 * np.pi / 64
        modes = np.cos(angle[:, None] * np.arange(3))
        for width in (420, 630, 1260):
            expected = profile() / width
            expected[0] -= (np.pi / width) ** 2 * (1 - 2 / (3 * width**2))
            for n in (2, 4, 8):
                t, w = gauss(n)
                r = np.hypot(width * t[:, None], 2 * np.sin(angle / 2))
                sampled = w @ ((np.pi / 64 / r) @ modes) ** 2
                np.testing.assert_allclose(
                    sampled + correction(width, n), expected, rtol=0, atol=1e-13
                )


if __name__ == "__main__":
    unittest.main()
