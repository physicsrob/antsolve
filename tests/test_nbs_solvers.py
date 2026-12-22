"""Check the range comparison independently of the old PyNEC predictions."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from compatibility.validation import nbs, score
from antsolve import NEC2, Galerkin


class RangeComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with nbs.EVIDENCE.open(newline="", encoding="ascii") as source:
            cls.recorded = list(csv.DictReader(source))

    def test_width_uses_first_crossings_around_forward_and_interpolates_in_db(self):
        # The sidelobes exceed the forward gain. The first crossings are
        # -4/3 and +3/2 degrees, so neither side can stand in for the other.
        db = np.array([13, 3, 9, 10, 8, 6, 14])
        self.assertAlmostEqual(nbs.beamwidth(np.arange(-3, 4), db), 17 / 6)
        with self.assertRaisesRegex(ValueError, "3 dB"):
            nbs.beamwidth(np.arange(-1, 2), np.array([5, 10, 9]))

    def test_nominal_range_inputs_exclude_prior_solver_results(self):
        rows = nbs.cases()
        self.assertEqual([float(r["NBS_dBd"]) for r in rows], [7.1, 9.2, 10.2, 12.25, 13.4, 14.2])
        self.assertEqual([int(r["elements"]) for r in rows], [3, 5, 6, 12, 17, 15])
        for row in rows:
            self.assertFalse({"reference_dBi", "antenna_dBi", "relative_dBd", "E_deg"} & row.keys())

    def test_each_solver_replays_the_dipole_and_three_element_yagi(self):
        for method in (NEC2(), Galerkin()):
            with self.subTest(solver=method.name):
                first = next(nbs.calculate(method))
                saved = next(row for row in self.recorded if row["solver"] == method.name)
                nbs.check([first], [saved])
                changed = dict(saved, reference_dBi="2.15")
                with self.assertRaisesRegex(ValueError, "reference_dBi"):
                    nbs.check([first], [changed])

    def test_existing_independent_scorer_recovers_all_gain_residuals(self):
        self.assertEqual(len(self.recorded), 12)
        for method in ("nec2", "default"):
            with self.subTest(solver=method), TemporaryDirectory() as folder:
                path = Path(folder) / "one_solver.csv"
                rows = [r for r in self.recorded if r["solver"] == method]
                with path.open("w", newline="", encoding="ascii") as target:
                    writer = csv.DictWriter(target, rows[0].keys())
                    writer.writeheader()
                    writer.writerows(rows)
                errors = score.nbs(path)
                for row in rows:
                    # Individual gains and differences are rounded separately in the CSV.
                    measured = float(row["NBS_dBd"])
                    error = errors[int(row["elements"])]["gain_db"]
                    self.assertAlmostEqual(float(row["difference_db"]), error, delta=2e-6)
                    self.assertAlmostEqual(float(row["relative_dBd"]), measured + error, delta=2e-6)
