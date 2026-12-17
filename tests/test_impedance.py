"""Keep later user-chosen reference impedance separate from EX normalization."""

import csv
import unittest

from compatibility.impedance import CASES, deck, replay
from compatibility.program import parse_program, Unsupported


def read(filename):
    with (replay.HERE / filename).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Impedance(unittest.TestCase):
    def test_controls(self):
        contents = read("results.tsv")
        data = {(r["program"], r["case"]): r for r in contents}
        self.assertEqual(len(data), len(contents))
        self.assertEqual(len(data), 8)
        z = set()
        for program in ("nec", "nec2dx-bz"):
            for case, label in CASES.items():
                row = data[program, case]
                self.assertEqual(replay.sha(deck(case)), row["input_sha256"])
                self.assertEqual(row["status"], "0")
                self.assertEqual(row["outcome"], "unknown_label" if label else "solved")
                self.assertEqual(row["feeds"], "0" if label else "2")
                self.assertEqual(row["factor"], "7.50000E+01" if case == "ex75" else "-")
                if not label:
                    z.add(row["impedance"])
        self.assertEqual(z, {"(50.4108-116.965j) (50.933-113.502j)"})

    def test_reader_distinguishes_labels_and_unsupported_control(self):
        parse_program(deck("plain"), "fixed-bz")
        for k, line, code in (("letter", 4, "ZO"), ("digit", 4, "Z0"), ("ex75", 5, "EX")):
            with self.assertRaises(Unsupported) as caught:
                parse_program(deck(k), "fixed-bz")
            self.assertEqual((caught.exception.line, caught.exception.code), (line, code))

    def test_pinned_sources(self):
        rows = read("sources.tsv")
        self.assertEqual([r["version"] for r in rows], list(replay.TARBALLS))
        for row in rows:
            self.assertEqual(replay.TARBALLS[row["version"]], row["archive_sha256"])
            self.assertEqual((row["letter"], row["digit"]), ("True", "False"))

    def test_partial_output_is_not_a_negative_control(self):
        text = "DATA CARD NO.  1   ZO  75\nFAULTY DATA CARD LABEL AFTER GEOMETRY SECTION\n"
        self.assertEqual(replay.observe(text, "letter")["outcome"], "unknown_label")
        for changed in (text.replace("ZO", "Z0"), text[:20], text + "ANTENNA INPUT PARAMETERS"):
            with self.assertRaises(ValueError):
                replay.observe(changed, "letter")
