"""Audit completeness and the fixed numerical criteria with the standard library."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from . import check


class Records(unittest.TestCase):
    def test_controls(self):
        data = check.predictions()
        maxima, moves = check.controls(data)
        self.assertEqual(len(data), 45)
        for trial in check.NUMERICAL:
            self.assertLess(moves[trial], 0.01)
        self.assertLess(maxima["fit_error"], 0.02)
        self.assertLess(maxima["residual"], 1e-8)
        self.assertLess(maxima["imbalance"], 0.001)

    def test_recorded_scores(self):
        """Replay the first comparison including the four engineering misses."""
        rows = check.predictions()
        chart = json.loads((check.HERE / "trace.json").read_text())
        data = check.compare(rows, chart)
        self.assertEqual([r["station"] for r in data if r["inside"]], [1.5])
        self.assertEqual([r["station"] for r in data if r["low"] > check.TOLERANCE], [2.0, 2.5])
        worst = max(r["error"] for r in data)
        rms = (sum(r["error"] ** 2 for r in data) / len(data)) ** 0.5
        self.assertAlmostEqual(worst, 0.11913, places=5)
        self.assertAlmostEqual(rms, 0.08896, places=5)
        second = json.loads((check.HERE / "figure2.json").read_text())
        more = check.crosscheck(rows, data, second)
        for main, other in zip(data, more, strict=True):
            self.assertGreater(other["min_G_mS"], main["G"].high)
            self.assertLess(other["chart_difference"], 0.034)
            self.assertGreater(other["error_via_Z"], check.TOLERANCE)
            self.assertLessEqual(other["magnitude_difference"], main["error"])

    def test_missing_or_corrupt(self):
        rows = check.read(check.HERE / "predictions.csv")

        def verify(records, expected):
            with TemporaryDirectory() as tmp:
                output = Path(tmp) / "predictions.csv"
                with output.open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, records[0].keys())
                    writer.writeheader()
                    writer.writerows(records)
                with self.assertRaisesRegex(ValueError, expected):
                    check.predictions(output)

        verify(rows[:-1], "missing")
        verify(rows + rows[:1], "duplicate")
        rows[0]["A_re"] = 0
        verify(rows, "wave sign")
