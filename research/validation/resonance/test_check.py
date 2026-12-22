"""Offline checks of the search path and the archived physical controls."""

import csv
from statistics import mean
import unittest

from . import cut
from .check import HERE, KEYS, compare, cut_sensitivity, replay, trace
from .search import HEIGHTS, MAX_X, SOLVERS


class Archive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frequency = trace([HERE / "frequency.csv"], False)
        cls.length = trace([HERE / "length.csv"], True)
        cls.start = cut.anchors()

    def test_replay(self):
        for inverse, records, name in (
            (False, self.frequency, "comparison.csv"),
            (True, self.length, "cuts.csv"),
        ):
            data = list(compare(records, inverse))
            self.assertEqual(len(data), len(HEIGHTS) * len(SOLVERS))
            with (HERE / name).open() as stream:
                table = list(csv.DictReader(stream))
            for actual, saved in zip(data, table, strict=True):
                self.assertEqual(saved, {k: "" if v is None else str(v) for k, v in actual.items()})
                self.assertEqual(actual["status"], "ok")
                self.assertEqual(actual["coarse_status"], "ok")
                self.assertLessEqual(abs(actual["image_X_ohm"]), MAX_X)
                if inverse:
                    self.assertAlmostEqual(
                        actual["error_mm"], actual["cut_mm"] - actual["height_mm"]
                    )
                else:
                    self.assertAlmostEqual(
                        actual["error_pct"],
                        100 * (actual["predicted_MHz"] / actual["measured_MHz"] - 1),
                    )
                self.assertEqual(actual["power_flag"], int(actual["power_defect"] > 0.01))

    def test_shared_cut_tolerance(self):
        for default, wire, bounds in ((0.25, 0.75, (-0.5, 0.5)), (2, 4, (-2, -2))):
            data = [
                dict(height_mm=h, solver=s, error_mm=e)
                for h in HEIGHTS
                for s, e in (("default", default), ("nec2", wire))
            ]
            self.assertEqual(cut_sensitivity(data, "nec2"), bounds)

    def test_scores_include_imbalanced_grids(self):
        frequency = list(compare(self.frequency, False))
        cuts = list(compare(self.length, True))
        for s, pct, mm, bad_f, bad_cut in (
            ("nec2", 0.731026, 2.108037, 10, 12),
            ("opennec", 0.731026, 2.108027, 10, 12),
            ("default", 0.830613, 2.321645, 0, 0),
        ):
            f = [r for r in frequency if r["solver"] == s]
            c = [r for r in cuts if r["solver"] == s]
            self.assertAlmostEqual(mean(abs(r["error_pct"]) for r in f), pct, 6)
            self.assertAlmostEqual(mean(abs(r["error_mm"]) for r in c), mm, 6)
            self.assertEqual(sum(r["power_flag"] for r in f), bad_f)
            self.assertEqual(sum(r["power_flag"] for r in c), bad_cut)
        for s in ("nec2", "opennec"):
            lo, hi = cut_sensitivity(cuts, s)
            self.assertAlmostEqual(lo, -0.2722, 4)
            self.assertAlmostEqual(hi, +0.3291, 4)

    def test_missing_or_extra_solve(self):
        for key in KEYS:
            data = self.frequency[key]
            for wrong in (data[:-1], [*data, data[-1]]):
                with self.subTest(key=key), self.assertRaises(ValueError):
                    replay(key, wrong)

    def test_search_without_measured_frequency(self):
        key = (74, "default", 2)
        data = self.frequency[key]
        self.assertEqual({r["size"] for r in data}, {"1567"})
        # The old calculation used the measured frequency to size its mesh.
        self.assertEqual({r["size"] for r in self.length[key]}, {"1480"})
        for field, value in (
            ("size", "1480"),
            ("span_mm", "5"),
            ("MHz", "886.73"),
            ("image_X_ohm", "nan"),
            ("image_R_ohm", "-1"),
            ("residual", "1"),
            ("reciprocity", "1"),
            ("power_defect", "0.01"),
        ):
            with self.subTest(field=field), self.assertRaises(ValueError):
                replay(key, [dict(data[0], **{field: value}), *data[1:]])

    def test_cut_anchor_and_target(self):
        key = (803, "nec2", 2)
        data = self.length[key]
        for i, field, value in (
            (0, "image_X_ohm", "3"),
            (1, "cut_mm", "800"),
            (1, "MHz", "91"),
            (1, "power_ratio", "0.5"),
        ):
            changed = [r.copy() for r in data]
            changed[i][field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                replay(key, changed, self.start)
