"""Offline checks for saved loads and networks across the GF boundary."""

import csv
from decimal import Decimal
from pathlib import Path
import unittest
from unittest.mock import patch

from compatibility.fortran.build import sha
from compatibility.fortran.driver import Guarded
from compatibility.frozen import CASES, EVIDENCE, PROGRAMS, deck, preflight, writer
from compatibility.frozen.replay import SAVED, invoke, load_fit
from compatibility.lineage.cards import fixed_records


class Frozen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with EVIDENCE.open(encoding="ascii", newline="") as stream:
            cls.rows = list(csv.DictReader(stream, delimiter="\t"))
        cls.primary = {r["case"]: r for r in cls.rows if r["program"] == "nec"}

    def test_reproduced_inputs_and_equal_numeric_tables(self):
        preflight()
        self.assertEqual(len(self.rows), 44)
        self.assertEqual(
            {(r["program"], r["case"]) for r in self.rows},
            {(p, k) for p in PROGRAMS for k in CASES},
        )
        for r in self.rows:
            p, k = r["program"], r["case"]
            self.assertEqual(r["input_sha256"], sha(deck(k)))
            self.assertEqual(r["direct_sha256"], sha(deck(k, True)))
            self.assertEqual(r["file_sha256"], "-" if k == "global" else SAVED[p][CASES[k][0]])
            for key in r.keys() - {"program", "file_sha256"}:
                self.assertEqual(r[key], self.primary[k][key])

    def test_same_selector_different_scope_and_restricted_controls(self):
        a, b = self.primary["broad"], self.primary["global"]
        self.assertEqual((a["shown"], b["shown"]), ("ALL", "ALL"))
        self.assertEqual((a["scope_5ohm"], b["scope_5ohm"]), ("8-14", "1-14"))
        self.assertEqual((a["R_ohm"], b["R_ohm"]), ("100.893", "119.976"))
        for k, label in [("absolute", "8 14"), ("tagged", "2 1 7")]:
            self.assertEqual(self.primary[k]["shown"], label)
            self.assertEqual(self.primary[k]["tables_sha256"], a["tables_sha256"])

    def test_same_reader_input_retains_the_stored_load(self):
        for plain, loaded in [("bare", "saved"), ("broad", "saved_broad")]:
            a, b = self.primary[plain], self.primary[loaded]
            self.assertEqual(a["input_sha256"], b["input_sha256"])
            self.assertNotEqual(a["file_sha256"], b["file_sha256"])
            self.assertEqual(Decimal(b["R_ohm"]) - Decimal(a["R_ohm"]), 9)
            self.assertEqual(a["X_ohm"], b["X_ohm"])
            self.assertEqual((a["saved_ohm"], b["saved_ohm"]), ("0", "9"))

    def test_both_terminals_and_both_drive_directions(self):
        for k, (_, _, group) in CASES.items():
            if not group:
                continue
            a, b = [
                next(r for r in fixed_records(deck(k, d)) if r[0] == group) for d in (False, True)
            ]
            self.assertEqual((a[1:5], b[1:5]), ((1, 4, 2, 4), (0, 4, 0, 11)))
            r = self.primary[k]
            self.assertEqual(
                (r["active"], r["drive"]), (group, "11" if k.endswith("_loaded") else "4")
            )
            self.assertLess(Decimal(r["port_error_A"]), Decimal("2e-7"))
            if group == "TL":
                self.assertEqual((a[6], b[6]), (0, Decimal("0.35")))
                delta = abs(Decimal(r["network_W"]) - Decimal(r["direct_network_W"]))
                self.assertGreater(delta, 0)
                self.assertLess(delta, Decimal("7e-18"))

    def test_power_discriminates_load_scopes_or_rejects_ambiguity(self):
        wire = [Decimal("0.0010000")] * 7
        magnitudes = wire + [Decimal("0.0020000")] * 7
        self.assertEqual(load_fit(magnitudes, Decimal("7.0000e-5")), (0, "8-14"))
        self.assertEqual(load_fit(magnitudes, Decimal("7.4500e-5")), (9, "8-14"))
        with self.assertRaisesRegex(ValueError, "expected one"):
            load_fit(wire * 2, Decimal("1.7500e-5"))
        with self.assertRaisesRegex(ValueError, "expected one"):
            load_fit(magnitudes, Decimal("1.0000"))

    def test_unsafe_inputs_stop_before_invocation(self):
        with patch("compatibility.frozen.OLD", "LD"), self.assertRaises(Guarded):
            preflight()
        for program, data, blob in [
            ("nec81", writer(False), None),
            ("nec", deck("nt"), None),
            ("nec", deck("nt"), b"wrong"),
        ]:
            with self.assertRaises(Guarded):
                invoke(Path(program), Path("."), data, blob)
