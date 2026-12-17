"""These tests need the pinned runtime, but no NEC or Fortran executable."""

import csv
import unittest
from pathlib import Path

from experiments.reference.deck import fields
from experiments.reference.fortran_records import cards, compare
from experiments.reference.fortran_runtime import Runtime
from experiments.reference.listing import solve_deck
from experiments.reference.models import MODELS, RESULTS


class Formats(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runtime = Runtime()

    def test_guard(self):
        with self.assertRaises(RuntimeError):
            Runtime(Path(__file__))

    def test_implied_decimals(self):
        for group, prefix in (("geometry", "GW  1   21"), ("control", "EX  0    1   11    0")):
            for value in (
                "3",
                "003.0",
                "2.5+01",
                "-12",
                "3D-2",
                "1 0",
                "3E0",
                "23-1",
                "+1E+3",
                "-0",
                "",
            ):
                with self.subTest(group=group, value=value):
                    text = prefix + value.rjust(10)
                    key, ints, vals = fields(text, "fixed")
                    self.assertEqual(
                        self.runtime.read[group](text.encode()), (key.encode(), *ints, *vals)
                    )
        with self.assertRaises(ValueError):
            self.runtime.read["control"](b"EXbad")
        self.assertEqual(self.runtime.read["control"](b"EN"), (b"EN",) + (0,) * 10)

    def test_decks(self):
        rows = list(cards(self.runtime))
        fixed = [r for r in rows if r["style"] == "fixed"]
        self.assertEqual(len(fixed), 92)
        for section, count in (("geometry", 423), ("control", 433)):
            self.assertEqual(sum(r[section + "_identical"] for r in fixed), count)
            self.assertFalse(
                any(r[section + "_rejected"] or r[section + "_different"] for r in fixed)
            )
        self.assertEqual(sum(r["geometry_rejected"] + r["control_rejected"] for r in rows), 657)

    def test_printed_rows(self):
        # Live, unrounded values go to the GNU writer. This includes the
        # negative feed reactance abutting the previous exponent.
        r = solve_deck((MODELS / "phased.nec").read_text())
        data = compare(self.runtime, r)
        self.assertEqual(data["feed_identical"], 2)
        self.assertEqual(data["wire_gnu"], 42)
        self.assertEqual(data["pattern_identical"], 3660)

    def test_archive(self):
        with (RESULTS / "fortran_rows.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 132)
        for section, total in (("feed", 136), ("wire", 8132), ("pattern", 450720)):
            self.assertEqual(sum(int(r[section + "_rows"]) for r in rows), total)
            for r in rows:
                self.assertEqual(r[section + "_numeric"], r[section + "_rows"])
                k = "wire_gnu" if section == "wire" else section + "_identical"
                self.assertEqual(r[k], r[section + "_rows"])
