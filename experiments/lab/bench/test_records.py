"""Audit completeness and the fixed numerical criteria with the standard library."""

import csv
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
