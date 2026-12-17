"""Adversarial reports and topology cases with independent Fortran observations."""

import unittest
from unittest.mock import patch

from compatibility.boundaries import examples
from compatibility.fortran.build import sha
from compatibility.fortran.driver import DX, FIXED, I3, Guarded, prepare
from compatibility.cases import cases
from compatibility.program import Unsupported, parse_program
from compatibility.reports import read_report, compare_reports
from compatibility.scorecard import ARCHIVE, index
from compatibility.writer import render


class BoundaryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.decks = {c.name: c.data for c in examples()}
        cls.observed = {r["name"]: r for r in index(ARCHIVE / "boundary/comparison.csv").values()}

    def test_coverage(self):
        self.assertEqual(set(self.decks), set(self.observed))
        for name, data in self.decks.items():
            r = self.observed[name]
            with self.subTest(name=name):
                self.assertEqual(r["input_sha256"], sha(data))
                self.assertEqual(r["reference"], "completed")
                if name in ("gap", "tap", "tiny-c"):
                    self.assertEqual(r["candidate"], "Unsupported")
                    with patch("compatibility.backend._plan") as plan:
                        with self.assertRaisesRegex(Unsupported, "connection|capacitance"):
                            render(data, "free", "numpy")
                        plan.assert_not_called()
                else:
                    self.assertEqual(r["identity"], "matched")
                    text = render(data, "free", "numpy")
                    self.assertEqual("LOADED TWICE" in text, name == "overlap")
                    self.assertEqual(r["candidate_double_warning"], r["reference_double_warning"])
                    if name == "global":
                        self.assertIn("     ALL ", text)

    def test_reference_discontinuities(self):
        def impedance(name):
            r = self.observed[name]
            return complex(float(r["reference_R"]), float(r["reference_X"]))

        self.assertEqual(impedance("gap"), 78.182 + 44.4002j)
        self.assertLess(impedance("rotated").imag, -7000)
        self.assertEqual(impedance("tap"), impedance("split-tap"))
        self.assertEqual(impedance("tiny-c"), impedance("no-c"))
        self.assertEqual(impedance("overlap") - impedance("empty-first"), 5 + 0j)

    def test_one_sided_contact_and_collinear_neighbours(self):
        asymmetric = self.decks["gap"].replace(b"GW 1 10", b"GW 1 20")
        with self.assertRaisesRegex(Unsupported, "connection"):
            parse_program(asymmetric, "free")
        closed = (
            self.decks["gap"]
            .replace(b"-.00001 .00001", b"0. .00001")
            .replace(b"0. 0. .00001 0.", b"0. 0. 0. 0.")
        )
        self.assertEqual(parse_program(closed, "free").executions[0].model.n, 20)

    def test_comments_are_literal_text(self):
        text = render(self.decks["comments"], "free", "numpy")
        report = read_report(text)
        self.assertEqual(sum(t.kind == "frequency" for t in report.tables), 1)
        self.assertEqual(read_report(text.replace("\n", "\r\n")), report)
        changed = text.replace("(other)", "(else!)")
        self.assertNotEqual(changed, text)
        with self.assertRaisesRegex(ValueError, "layout"):
            compare_reports(read_report(changed), report)

    def test_malformed_columns_never_compare_as_equal(self):
        text = render(self.decks["comments"], "free", "numpy")
        feed = text.split("(WATTS)\n")[1].splitlines()[0]
        self.assertEqual(int(feed[6:12]), 11)
        corrupt = (
            feed[:6] + "   1_1" + feed[12:],
            feed[:24] + "    1.0E-999" + feed[36:],
            "\t" + feed[1:],
            "\r" + feed[1:],
        )
        for row in corrupt:
            with self.subTest(row=row):
                self.assertEqual(len(row), len(feed))
                with self.assertRaises(ValueError):
                    read_report(text.replace(feed, row))

    def test_native_capacity_is_build_specific(self):
        for profile in (DX, I3, FIXED):
            for item in cases(profile.style):
                if item.name not in ("reflector_free", "reflector_soil"):
                    continue
                with self.subTest(profile=profile.solver, case=item.name):
                    with self.assertRaises(Guarded):
                        prepare(item.data, profile)
                    if profile == FIXED:
                        with self.assertRaises(Guarded):
                            prepare(item.data, profile, native_capacity=True)
                    else:
                        deck, ground = prepare(item.data, profile, native_capacity=True)
                        self.assertEqual(deck, item.data)
                        self.assertEqual(ground is None, item.name == "reflector_free")


if __name__ == "__main__":
    unittest.main()
