"""Check native evidence offline. Regenerating it requires the two Fortran builds."""

from collections import Counter
import csv
from hashlib import sha256
import unittest

from compatibility.grammar import FIXED, FREE, PROFILES, trials
from compatibility.grammar.replay import ARCHIVE, interpret


class LexicalEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with ARCHIVE.open(encoding="ascii", newline="") as stream:
            cls.rows = list(csv.DictReader(stream, delimiter="\t"))
        cls.by_key = {(r["profile"], r["name"]): r for r in cls.rows}

    def test_exact_inputs(self):
        self.assertEqual(len(self.by_key), len(self.rows))
        inputs = {(p, name): raw for p in PROFILES for name, raw in trials(p)}
        self.assertEqual(inputs.keys(), self.by_key.keys())
        self.assertEqual(
            Counter(p for p, _ in inputs), {p: 35 if p in FREE else 30 for p in PROFILES}
        )
        for key, raw in inputs.items():
            profile, _ = key
            row = self.by_key[key]
            self.assertEqual(sha256(raw).hexdigest(), row["input_sha256"])
            self.assertRegex(row["listing_sha256"], r"^[a-f0-9]{64}$")
            lines = raw.splitlines()
            self.assertEqual(len(lines), 6)
            self.assertEqual(lines[0].upper(), b"CE")
            self.assertEqual(lines[1][:2].upper(), b"GW")
            self.assertEqual(lines[2], b"GE")
            self.assertEqual(lines[3][:2].upper(), b"EX")
            self.assertEqual(lines[4:], [b"XQ", b"EN"])
            for idx, card in enumerate(lines):
                width = 81 if profile == "nec81" and idx == 1 else 80
                self.assertLessEqual(len(card), width)
                if profile in FREE:
                    self.assertLess(len(card), width)
                    tokens = card[2:].split(b"!")[0].replace(b",", b" ").split(b" ")
                    fields = [t for t in tokens if t]
                    self.assertLessEqual(len(fields), 9 if idx == 1 else 10)
                    self.assertTrue(all(len(t) < 20 for t in fields))
        with self.assertRaises(ValueError):
            list(trials("unknown"))

    def test_complete_and_diagnostic_counts(self):
        self.assertEqual(sum(r["en"] == "1" for r in self.rows), 136)
        self.assertEqual(sum(r["status"] == "0" and r["en"] == "0" for r in self.rows), 15)
        for row in self.rows:
            self.assertEqual(row["en"], row["trailer"])
            if row["en"] == "1":
                self.assertEqual((row["status"], row["diagnostic"], row["echo"]), ("0", "-", "EX"))
                echo = complex(float(row["f1"]), float(row["f2"]))
                v = complex(float(row["v_real"]), float(row["v_imag"]))
                self.assertEqual(v, echo if echo else 1)
            else:
                self.assertNotEqual(row["diagnostic"], "-")
                self.assertEqual((row["v_real"], row["v_imag"]), ("-", "-"))

    def test_free_separator_and_exponent_rules(self):
        for profile in FREE:
            baseline = self.by_key[profile, "point"]["listing_sha256"]
            for name in (
                "no_gap",
                "leading_comma",
                "two_commas",
                "space_between_commas",
                "trailing_comma",
                "two_trailing",
                "comment_comma",
                "int_dot",
                "bang_attached",
                "bang_after_space",
                "lower_EX",
                "lower_GW",
                "lower_CE",
                "tab_split",
                "digits",
                "plus",
            ):
                self.assertEqual(self.by_key[profile, name]["listing_sha256"], baseline)
            for name in ("exp_E", "lower_e", "point_E", "point_D", "lower_d", "point_signed_power"):
                self.assertEqual(self.by_key[profile, name]["f1"], "1.2")
            for name in ("exp_D", "signed_power", "double_point", "int_fraction"):
                row = self.by_key[profile, name]
                self.assertEqual(row["stop_card_error"], "1")
                self.assertEqual(
                    row["diagnostic"], "integer-3" if name == "int_fraction" else "real-1"
                )
                self.assertEqual(row["channel"], "report" if profile == "nec2dx" else "stdout")
            self.assertEqual(self.by_key[profile, "inner_blank"]["v_imag"], "2.0")
        for name, _ in trials("nec2d"):
            row = self.by_key["nec2d", name]
            if row["en"] == "1":
                self.assertEqual(row, {**self.by_key["nec2dx", name], "profile": "nec2d"})

    def test_fixed_implied_decimals_and_blanks(self):
        for profile in FIXED:
            bz = profile.endswith("-bz")
            for name in ("exp_E", "exp_D", "signed_power", "lower_e"):
                self.assertEqual(self.by_key[profile, name]["f1"], "0.0012")
            self.assertEqual(self.by_key[profile, "digits"]["f1"], "0.012")
            self.assertEqual(self.by_key[profile, "inner_blank"]["f1"], "0.102" if bz else "0.012")
            self.assertEqual(self.by_key[profile, "end_blank"]["f1"], "0.12" if bz else "0.012")
            self.assertEqual(self.by_key[profile, "inner_tag_blank"]["tag"], "102" if bz else "12")
            self.assertEqual(self.by_key[profile, "comma_padding"]["f1"], "0.012")
            self.assertEqual(self.by_key[profile, "blank_real"]["f1"], "0.0")
            self.assertEqual(
                self.by_key[profile, "implicit_radius"]["listing_sha256"],
                self.by_key[profile, "point"]["listing_sha256"],
            )
        for profile in PROFILES:
            row = self.by_key[profile, "with_comma"]
            self.assertEqual((row["v_real"], row["v_imag"]), ("12.0", "3.0"))

    def test_fixed_diagnostics_and_case(self):
        for profile in FIXED:
            for name in ("double_point", "bang_attached", "bang_after_space"):
                row = self.by_key[profile, name]
                self.assertEqual(
                    (row["diagnostic"], row["channel"], row["status"]),
                    ("floating-read", "stderr", "2"),
                )
            row = self.by_key[profile, "lower_EX"]
            self.assertEqual(
                (row["echo"], row["f1"], row["diagnostic"]), ("ex", "12.0", "control-label")
            )
            self.assertEqual(self.by_key[profile, "lower_GW"]["diagnostic"], "geometry-label")
            self.assertEqual(
                self.by_key[profile, "lower_CE"]["diagnostic"],
                "comment-label" if profile == "nec81" else "-",
            )

    def test_missing_listing_and_unclassified_stops(self):
        with self.assertRaisesRegex(ValueError, "unclassified"):
            interpret(0, "", "", "")
        with self.assertRaisesRegex(ValueError, "unclassified"):
            interpret(2, " RUN TIME =     1.000\n", "", "Bad value during floating point read")
        row = interpret(0, "FAULTY DATA CARD LABEL AFTER GEOMETRY SECTION", "", "")
        self.assertEqual((row["en"], row["diagnostic"]), (0, "control-label"))


if __name__ == "__main__":
    unittest.main()
