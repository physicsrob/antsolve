"""Mutate independent report fields. No native executable or recovered replay required."""

import unittest

from compatibility.acceptance import compare
from compatibility.cases import cases
from compatibility.network_reports import read_report
from compatibility.reports import CUTS
from compatibility.writer import render


def replace_field(text, kind, column, value, row=0):
    layout = read_report(text).layout
    index = [i for i, x in enumerate(layout) if isinstance(x, tuple) and x[0] == kind][row]
    lines = text.splitlines()
    line = lines[index]
    end = CUTS[kind][column]
    start = CUTS[kind][column - 1] if column else 0
    payload = value(float(line[start:end])) if callable(value) else value
    lines[index] = line[:start] + payload.rjust(end - start) + line[end:]
    return "\n".join(lines) + "\n"


class ReportChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The old writer supplies ordinary text to mutate, never expected scores.
        decks = {c.name: c.data for c in cases("free") if c.family == "control"}
        cls.text = render(decks["electric_magnetic"], "free", "numpy", "nec2d")
        cls.sweep = render(decks["fr_rp"], "free", "numpy", "nec2d")

    def test_adjacent_rounding_does_not_gate_or_disappear(self):
        candidate = replace_field(self.text, "feed", 6, lambda x: f"{x + 0.0001:.5E}")
        candidate = replace_field(candidate, "RP", 4, lambda x: f"{x + 0.02:.2f}", row=1)
        result = compare(self.text, candidate.replace("\n", "\r\n"))
        self.assertTrue(result.passed, result.note)
        self.assertEqual(result.different_fields, 2)
        self.assertAlmostEqual(result.worst["total_gain_dB"].error, 0.02)

    def test_behavior_requires_connections_sources_and_observation_grid(self):
        for kind, column, changed in [
            ("segment", 10, "9"),
            ("segment", 3, "0.00002"),
            ("feed", 1, "12"),
            ("feed", 2, "1.00001E+00"),
            ("NE", 0, "0.1001"),
            ("RP", 0, "0.01"),
        ]:
            with self.subTest(kind=kind, column=column):
                result = compare(self.text, replace_field(self.text, kind, column, changed))
                self.assertFalse(result.behavior)
                self.assertTrue(result.layout, result.note)
                self.assertIsNone(result.numerical)
                self.assertFalse(result.passed)

    def test_sweep_order_and_missing_row(self):
        lines = self.sweep.splitlines()
        layout = read_report(self.sweep).layout
        i, j, _ = [i for i, x in enumerate(layout) if x == ("frequency",)]
        lines[i], lines[j] = lines[j], lines[i]
        self.assertFalse(compare(self.sweep, "\n".join(lines)).behavior)
        lines = self.sweep.splitlines()
        del lines[layout.index(("RP", 120))]
        result = compare(self.sweep, "\n".join(lines))
        self.assertFalse(result.behavior)
        self.assertFalse(result.layout)

    def test_units_precision_and_truncation(self):
        for candidate in [
            self.text.replace("IMPEDANCE (OHMS)", "IMPEDANCE (OHM )"),
            replace_field(self.text, "feed", 2, "1.0000E+00"),
            self.text.replace("100.00 PERCENT", " 100.0 PERCENT"),
        ]:
            result = compare(self.text, candidate)
            self.assertTrue(result.behavior and result.numerical)
            self.assertFalse(result.layout)
            self.assertEqual(result.different_fields, 0)
        malformed = compare(self.text, self.text.rsplit(" RUN TIME =", 1)[0])
        self.assertFalse(malformed.layout)
        self.assertIsNone(malformed.behavior)
        self.assertFalse(malformed.passed)

    def test_disk_diagnostics_are_required_but_cpu_seconds_can_change(self):
        marker = " CP TIME TAKEN FOR FACTORIZATION =  1.00000E-03\n"
        reference = marker + self.text
        self.assertTrue(
            compare(reference, reference.replace("1.00000E-03", "2.50000E-03", 1)).passed
        )
        missing = compare(reference, self.text)
        self.assertTrue(missing.behavior and missing.numerical)
        self.assertFalse(missing.layout)

    def test_each_observable_is_gated(self):
        for kind, col, row, value, label in [
            ("feed", 6, 0, "4.00000E+01", "feed_impedance_ohm"),
            ("current", 6, 0, "1.0000E-02", "current"),
            ("current", 9, 0, "0.000", "current_polar"),
            ("NE", 7, 0, "1.0000E+00", "NE_field"),
            ("NH", 4, 0, "12.00", "NH_field"),
            ("RP", 4, 1, lambda x: f"{x + 0.03:.2f}", "total_gain_dB"),
            ("RP", 9, 1, lambda x: f"{x + 0.1:.2f}", "RP_field"),
            ("RP", 7, 1, "        ", "sense"),
        ]:
            with self.subTest(observable=label):
                result = compare(self.text, replace_field(self.text, kind, col, value, row))
                self.assertTrue(result.behavior and result.layout, result.note)
                self.assertFalse(result.numerical)
                self.assertEqual(result.worst[label].violations, 1)

    def test_nulls_still_check_complex_fields_and_spurious_lobes(self):
        candidate = replace_field(self.text, "RP", 4, "-140.00")
        candidate = replace_field(candidate, "RP", 9, "179.99")
        result = compare(self.text, candidate)
        self.assertTrue(result.passed, result.note)
        self.assertEqual(result.changed_gain_floors, 1)
        self.assertEqual(result.different_fields, 2)
        for col, change in [(3, "-35.00"), (4, "-35.00"), (10, "1.00000E-03")]:
            self.assertFalse(compare(self.text, replace_field(self.text, "RP", col, change)).passed)

    def test_invalid_magnitudes_and_null_codes_cannot_hide_behind_tolerances(self):
        negative = replace_field(self.text, "RP", 8, lambda x: f"{-x:.5E}", row=1)
        negative = replace_field(negative, "RP", 9, lambda x: f"{x-180:.2f}", row=1)
        self.assertIn("negative printed magnitude", compare(self.text, negative).note)
        for column, value in [(3, "-800.00"), (4, "-200.01"), (5, "1.10000")]:
            invalid = replace_field(self.text, "RP", column, value)
            self.assertFalse(compare(self.text, invalid).passed)

    def test_no_relative_division_by_zero_in_budget(self):
        key = "NETWORK LOSS  = 0.0000E+00"
        self.assertIn(key, self.text)
        for value, expected in [("1.0000E-12", True), ("1.0000E-04", False)]:
            text = self.text.replace(key, "NETWORK LOSS  = " + value)
            self.assertEqual(compare(self.text, text).numerical, expected)

    def test_unparsed_request_cannot_pass_even_with_identical_text(self):
        text = self.text.replace("   RP   0", "   RP   2")
        self.assertNotEqual(text, self.text)
        result = compare(text, text)
        self.assertFalse(result.passed)
        self.assertIsNone(result.layout)
        self.assertIn("unverified", result.note)

    def test_unsupported_diagnostics_cannot_pass_as_literal_text(self):
        # EX 10 on one isolated feed is an ordinary solve. EX 11 also
        # asks for an impedance summary, absent from this listing.
        for code, flag in (("EX", 1), ("EX", 11), ("RP", 500)):
            lines = self.text.splitlines(keepends=True)
            i = next(
                i
                for i, line in enumerate(lines)
                if "DATA CARD NO." in line and f"   {code} " in line
            )
            row = lines[i]
            start = row.index(f"   {code} ") + 3 + 2 + 4 + 6 + 6
            lines[i] = row[:start] + f" {flag:5d}" + row[start + 6 :]
            text = "".join(lines)
            with self.subTest(code=code, flag=flag):
                score = compare(text, text)
                self.assertFalse(score.passed)
                self.assertIsNone(score.numerical)
                self.assertIn("normalization" if flag == 500 else "unverified", score.note)

    def test_network_declarations_require_endpoint_order_and_line_type(self):
        start = self.text.index("- - - ANTENNA INPUT PARAMETERS - - -")
        endpoints = "   " + "".join(f"{i:6d}" for i in (1, 4, 2, 11)) + " "
        for kind in ("NT", "TL"):
            label = "TRANSMISSION LINE" if kind == "TL" else "ADMITTANCE MATRIX ELEMENTS"
            suffix = "   STRAIGHT" if kind == "TL" else " " * 11
            row = endpoints + "".join(f"{x:14.4E}" for x in (50, 0.2, 0, 0, 0, 0)) + suffix
            section = (
                f"- - - NETWORK DATA - - -\n\n - FROM -  - TO -  {label}\n TAG\n NO.\n{row}\n\n"
            )
            text = self.text[:start] + section + self.text[start:]
            score = compare(text, text)
            self.assertTrue(score.passed, score.note)
            changed = text.replace(row, row.replace("    11 ", "    12 ", 1))
            self.assertFalse(compare(text, changed).behavior)
            if kind == "TL":
                self.assertFalse(compare(text, text.replace("STRAIGHT", "CROSSED ")).behavior)
                rounded = text.replace("2.0000E-01", "2.0001E-01")
                self.assertTrue(compare(text, rounded).passed)
            else:
                changed = text.replace("2.0000E-01", "2.0001E-01")
                self.assertFalse(compare(text, changed).behavior)

    def test_network_terminal_is_distinct_from_drive(self):
        title = "- - - ANTENNA INPUT PARAMETERS - - -"
        start = self.text.index(title)
        block = self.text[start : self.text.index("\n\n", start + len(title) + 2)]
        terminal = block.replace(
            "ANTENNA INPUT PARAMETERS", "STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS"
        )
        # Network headings begin fifteen columns before a feed heading.
        reference = self.text[: start - 15] + terminal + "\n\n" + " " * 42 + self.text[start:]
        candidate = replace_field(reference, "feed", 2, "2.00000E+00")
        result = compare(reference, candidate)
        self.assertTrue(result.behavior and result.layout, result.note)
        self.assertEqual(result.worst["terminal_voltage_V"].violations, 1)
        self.assertEqual(result.worst["feed_current_A"].violations, 0)
