"""Negative checks for the independent GNU plot reader."""

import unittest

from compatibility import plot_reports
from necneo import simulate
from necneo.plots import plot_artifacts
from tests.test_plot_reference import checked_inputs


def pair(name, filename="PLTDAT.NEC"):
    deck = checked_inputs()[name]
    r = simulate(deck)
    raw = plot_artifacts(r.program, r.results)[filename]
    check = plot_reports.compare if filename == "PLTDAT.NEC" else plot_reports.compare_geometry

    def verify(candidate, *, text=r.listing, source=deck):
        check(raw, candidate, reference_text=r.listing, candidate_text=text, deck=source)

    verify(raw)
    return verify, raw


class PlotReader(unittest.TestCase):
    def test_reject_broken_order_precision_and_shape(self):
        check, data = pair("rp_2_1_3")
        rows = data.splitlines(keepends=True)
        check(data.replace(b"\n", b"\r\n"))
        for changed in (
            None,
            b"",
            data[:-1],
            data + rows[-1],
            data + b"\n",
            data[1:],
            rows[1] + rows[0] + b"".join(rows[2:]),
            rows[2] + b"".join(rows[1:]),
            b"nan".rjust(26) + data[26:],
            data[:21] + b"\t" + data[22:],
            data[:20] + b" " + data[21:],
            data[:21] + b"0" + data[22:],
            b" " * 26 + data[26:],
        ):
            with self.subTest(changed=str(changed)[:85]), self.assertRaises(ValueError):
                check(changed)

    def test_plot_coordinate_agreement_exceeds_listing_precision(self):
        check, data = pair("rp_1_0_3")
        self.assertEqual(float(data[:26]), 15)
        candidate = b"   15.000100000000000     " + data[26:]
        with self.assertRaisesRegex(ValueError, "sample coordinates"):
            check(candidate)
        with self.assertRaisesRegex(ValueError, "differ from input"):
            check(data, source=checked_inputs()["rp_2_0_3"])

    def test_gain_and_field_each_checked_against_listing(self):
        check, data = pair("rp_2_1_3")
        rows = data.splitlines(keepends=True)
        for index in (0, 1):
            changed = rows.copy()
            original = changed[index]
            changed[index] = original[:26] + b"   123.45678901234567     " + original[52:]
            with self.assertRaisesRegex(ValueError, "inconsistent with listing"):
                check(b"".join(changed))

    def test_geometry_and_signed_indices(self):
        check, data = pair("geometry_one", "fort.8")
        self.assertEqual(len(data.splitlines()), 7)
        for changed in (
            data.replace(b"           2\n", b"          -2\n", 1),
            data[219:],
            data[:-1],
            data.replace(b"E-002", b"E-003", 1),
        ):
            self.assertNotEqual(data, changed)
            with self.assertRaises(ValueError):
                check(changed)
        with self.assertRaisesRegex(ValueError, "without geometry"):
            check(data, source=checked_inputs()["late"].replace(b"PL 1 1\n", b""))

    def test_complex_punctuation_and_surface_density(self):
        for name in ("patch_4", "NH_1_4", "NE_1_2", "continued_ex"):
            check, data = pair(name)
            for old, new in ((b"(", b" "), (b",", b";"), (b")", b" ")):
                with self.subTest(name=name, old=old), self.assertRaises(ValueError):
                    check(data.replace(old, new, 1))
        check, data = pair("patch_4")
        rows = data.splitlines(keepends=True)
        self.assertNotEqual(rows[-1], rows[-2])
        with self.assertRaisesRegex(ValueError, "inconsistent with listing"):
            check(b"".join(rows[:-1] + [rows[-2]]))

    def test_empty_versus_absent(self):
        check, data = pair("late")
        self.assertEqual(data, b"")
        for changed in (None, b"\n", b"  0\n"):
            with self.assertRaises(ValueError):
                check(changed)

    def test_selected_print_rows_follow_pt(self):
        check, data = pair("selected")
        self.assertEqual(len(data.splitlines()), 3)
        with self.assertRaises(ValueError):
            check(data + data)
        with self.assertRaises(ValueError):
            check(data[:-55])

    def test_cross_job_geometry_emitted_before_new_plot_requests(self):
        check, data = pair("carry_change")
        rows = data.splitlines(keepends=True)
        self.assertEqual(len(rows), 20)
        with self.assertRaises(ValueError):
            check(b"".join(rows[:7] + rows[14:]))
        with self.assertRaises(ValueError):
            check(b"".join(rows[:7] + rows[14:] + rows[7:14]))
