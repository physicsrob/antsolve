"""Recheck fixed comparisons from the stored measurements with only Python."""

import unittest

from experiments.assembly.wirecheck.tables import HERE as WIRECHECK, number, read
from . import check


class Records(unittest.TestCase):
    def test_free_space(self):
        """Keep the earlier support reaction, slope and one-watt fields."""
        prior = {r["grid"]: r for r in read(WIRECHECK / "support.csv")}
        rows = check.records()
        for grid in check.COMMON:
            control = prior["fine" if grid.startswith("power_") else grid]
            for loaded in ("0", "1"):
                with self.subTest(grid=grid, support=loaded):
                    row = rows[grid, "free", loaded]
                    suffix = "" if int(loaded) else "0"
                    z = number(control, "Z" + suffix)
                    self.assertLess(abs(number(row, "Z") - z), 1e-6)
                    for key in ("Fp", "Fq"):
                        f = number(control, key + suffix)
                        self.assertLess(abs(number(row, key + "1") - f), 5e-6)
                    if int(loaded):
                        slope = number(control, "slope")
                        self.assertLess(abs(number(row, "slope") - slope), 1e-6)

    def test_resolution(self):
        for lifted, count in ((False, 42), (True, 20)):
            report = check.reference_report(lifted=lifted)
            self.assertEqual(len(report), count)
            for row in report:
                with self.subTest(
                    lifted=lifted,
                    medium=row["medium"],
                    support=row["support"],
                    quantity=row["quantity"],
                ):
                    self.assertEqual(row["status"], "resolved")
                    self.assertLess(row["balance_pct"], 0.1)

    def test_omission(self):
        for lifted in (False, True):
            rows = check.records(lifted=lifted)
            for loaded in ("0", "1"):
                row = rows["fine", "soil", loaded]
                self.assertGreater(check.metrics(row)["omission_pct"], 0.1)
