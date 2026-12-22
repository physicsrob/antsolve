"""Checks on position, sign, angular response and raw-data integrity."""

import csv
import io
import math
import unittest

from . import pickup as model
from . import rods
from .response import check_nominal, comparison, deltas, read_trials, response


class RecordedProbe(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with model.SAVED.open() as stream:
            cls.rows = read_trials(stream)

    def test_signs_and_feed_normalization(self):
        for (case, run, angle, beta), signals in self.rows.items():
            common, differential = response(self.rows, case, run, beta, angle)
            scale = signals["feed"] / self.rows[case, run, angle, 0.0]["probe1"]
            self.assertAlmostEqual(common + differential, signals["probe1"] * scale)
            self.assertAlmostEqual(common - differential, signals["probe2"] * scale)
            if beta == 0:
                self.assertAlmostEqual(common + differential, signals["feed"])

    def test_same_currents_and_voltages_as_report(self):
        check_nominal(self.rows)
        changed = self.rows.copy()
        key = "folded250", "nominal", "side", 0.25
        changed[key] = {**changed[key], "second": -changed[key]["second"]}
        with self.assertRaisesRegex(ValueError, "different currents"):
            check_nominal(changed)

    def test_grid_and_calibration(self):
        self.assertEqual(len(list(comparison(self.rows))), 3 * 5 * 5 * 3)
        for case in rods.HEIGHT:
            for beta, _ in rods.cuts(case):
                signals = response(self.rows, case, "refined", beta)
                raw = self.rows[case, "refined", "toward", beta]
                self.assertAlmostEqual(signals[0] + signals[1], raw["first"])
                self.assertAlmostEqual(signals[0] - signals[1], raw["second"])
        self.assertLess(max(deltas(self.rows, "refined", "rule")), 0.01)

    def test_reject_swaps_or_damaged_records(self):
        with model.SAVED.open() as f:
            rows = list(csv.DictReader(f))
        for change in (
            {"orientation": "side"},
            {"probe1_real_mA_V": "nan"},
            {"feed_real_mA_V": "1e6"},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                damaged = io.StringIO()
                writer = csv.DictWriter(damaged, tuple(rows[0]))
                writer.writeheader()
                writer.writerow({**rows[0], **change})
                writer.writerows(rows[1:])
                damaged.seek(0)
                read_trials(damaged)


class ParallelPair(unittest.TestCase):
    def test_against_exact_tem_field(self):
        import numpy as np

        # Exact transverse H of two opposite unit currents. The two
        # current foci are inside the conductors, offset from their axes.
        f = math.sqrt((rods.SPACING / 2) ** 2 - rods.RADIUS**2)

        def field(points):
            h = np.zeros_like(points)
            for sign in (1, -1):
                r = points.copy()
                r[:, 0] += sign * f
                r[:, 2] = 0
                h += sign * np.cross([0, 0, 1], r) / ((2 * math.pi) * (r * r).sum(1, keepdims=True))
            return h

        expected = [model.tem_factor(a) for a in model.ANGLES]
        self.assertGreater(expected[0], 1)
        self.assertLess(expected[2], 1)
        sensed = model.sample(field, [0.0], 8)
        np.testing.assert_allclose(sensed[0, :, 0], expected, rtol=1e-12)
        np.testing.assert_allclose(sensed[1, :, 0], -np.array(expected), rtol=1e-12)
