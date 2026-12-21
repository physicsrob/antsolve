"""Analytic and synthetic controls for the registration calculations."""

import unittest

from experiments.lab.fixture.check import MHZ_PER_UNIT, Sample
from experiments.lab.registration.study import Marker, bounds, fit, grids, match, paired


class RegistrationTest(unittest.TestCase):
    def test_correspondence_uses_ordinate_after_order_and_count(self):
        def point(x, y):
            return Sample("G", x, y, 0, 0)

        ref = [point(0.30, 1), point(0.31, 1.5), point(0.40, 5)]
        data = [point(0.29, 0.9), point(0.30, 1.01), point(0.311, 1.49), point(0.40, 9)]
        self.assertEqual(match(ref, data, 1), {1: 0, 2: 1})

    def test_shifted_label_control_protects_target_markers(self):
        samples = {f"G{i}": Sample("G", i, i, 0, 0) for i in range(10)}
        for offset in (-1, 1):
            data = list(paired(samples, samples, "x", offset))
            self.assertEqual([p.u for p in data if p.held], [4, 5, 6])
            self.assertFalse(any(4 <= p.v <= 6 for p in data if not p.held))

    def test_interval_fit_is_not_fixed_to_center_estimates(self):
        for sign in [-1, 1]:
            p = Marker("B", False, sign * 2, 0.5, sign * 4, 0.25)
            self.assertEqual(bounds([p], "scale"), (3.75 / 2.5, 4.25 / 1.5))
        line = [Marker("G", False, x, 0, 1 + 2 * x, 0) for x in (-1, 0, 2)]
        self.assertEqual(bounds(line, "affine"), (2, 2))
        for family in ("scale", "shift", "identity"):
            self.assertIsNone(bounds(line, family))
        self.assertIsNone(bounds(line + [Marker("G", True, 0, 0, 5, 0)], "affine"))

    def test_affine_prediction_ignores_holdout_and_is_invariant_to_relabeling(self):
        for shift, scale in ((0, 1), (10, 1), (0, 1.02)):
            points = [
                Marker("G", x == 3, shift + scale * x, 0, y, 0)
                for x, y in ((1, 3), (2, 5), (3, 100))
            ]
            a, b = fit(points, "affine")
            self.assertAlmostEqual(a + b * points[-1].u, 7)

    def test_dense_grid_saturates_at_every_phase(self):
        samples = [Sample("B", 0.43, 0, 7 / MHZ_PER_UNIT, 0)]
        dense = list(grids({0: samples}))[-1]
        self.assertEqual(dense["step_MHz"], 12.5)
        self.assertEqual(dense["phase_min"], 1)
        self.assertEqual(dense["phases_as_good"], 200)


if __name__ == "__main__":
    unittest.main()
