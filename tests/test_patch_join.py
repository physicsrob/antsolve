"""Offline checks of the GF cube experiments."""

import csv
from decimal import Decimal
from pathlib import Path
import unittest
from unittest.mock import patch

from compatibility.fortran.build import sha
from compatibility.fortran.driver import Guarded
from compatibility.patch_join import CASES, EVIDENCE, PROGRAMS, WRITER, deck, preflight
from compatibility.patch_join.replay import (
    CHILDREN,
    SAVED,
    STARS,
    connections,
    faces,
    invoke,
    patch_data,
)


class PatchJoin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with EVIDENCE.open(encoding="ascii", newline="") as stream:
            cls.rows = list(csv.DictReader(stream, delimiter="\t"))
        cls.primary = {r["case"]: r for r in cls.rows if r["program"] == "nec"}

    def test_exact_inputs_and_agreement_among_three_builds(self):
        preflight()
        self.assertEqual(len(self.rows), 12)
        self.assertEqual(
            {(r["program"], r["case"]) for r in self.rows},
            {(p, k) for p in PROGRAMS for k in CASES},
        )
        for row in self.rows:
            name = row["case"]
            self.assertEqual(row["input_sha256"], sha(deck(name)))
            self.assertEqual(row["direct_sha256"], sha(deck(name, True)))
            self.assertEqual(row["file_sha256"], SAVED[row["program"]])
            for field, value in row.items():
                if field != "program" and not field.endswith("sha256"):
                    self.assertEqual(value, self.primary[name][field])

    def test_count_and_index_changes(self):
        for name, new, children, icon in [
            ("up", 17, "7-10", 10007),
            ("down", 17, "7-10", 10007),
            ("extra", 29, "13-16", 10013),
        ]:
            row = self.primary[name]
            self.assertEqual(
                (row["new_unknowns"], row["children"], row["icon"]), (str(new), children, str(icon))
            )
            self.assertEqual(row["direct_icon"], "10002")
            direct = faces(name, True)
            saved = faces(name)
            self.assertEqual(direct[1:5], CHILDREN)
            self.assertEqual(saved[-4:], CHILDREN)
            self.assertEqual(sum(p[6] for p in CHILDREN), saved[1][6])
            self.assertCountEqual(direct, saved[:1] + saved[2:])
            self.assertEqual(int(row["patches"]), int(row["direct_patches"]) + 1)

    def test_old_index_current_and_the_gap_control(self):
        for name in ("up", "down", "extra"):
            row = self.primary[name]
            self.assertEqual(
                (row["old_index"], row["z_field"], row["z_lambda"]), ("2", STARS, "500.000")
            )
            self.assertLess(
                max(Decimal(row[k]) for k in ("old_t1_A_m", "old_t2_A_m")), Decimal("8e-20")
            )
        a, b = self.primary["extra"], self.primary["gap"]
        self.assertEqual(int(a["new_unknowns"]) - int(b["new_unknowns"]), 10)
        self.assertEqual((b["z_field"], b["z_lambda"], b["icon"]), ("1.00000", "0.050", "0"))
        self.assertGreater(Decimal(b["old_t1_A_m"]), Decimal("4e-6"))
        self.assertEqual((a["R_ohm"], a["X_ohm"]), ("287.427", "476.703"))
        self.assertEqual((b["R_ohm"], b["X_ohm"]), ("38.0901", "-240.901"))

    def test_differences_limited_to_very_small_components(self):
        for name, row in self.primary.items():
            diffs = (row["current_diffs"], row["phase_diffs"])
            self.assertEqual(diffs, ("18", "6") if name in ("up", "down") else ("0", "0"))
            self.assertLessEqual(Decimal(row["max_diff_A_m"]), Decimal("1.4e-19"))
            self.assertLess(Decimal(row["max_at_phase_A_m"]), Decimal("1.3e-19"))

    def test_tightly_packed_connection_fields(self):
        table = "SEGMENTATION DATA\n"
        for i in range(1, 8):
            leading = f" {i} 0 0 {8.5-i} 1 -90 0 .02".ljust(78)
            table += f"{leading}{i-1:5}{i:5}{i+1 if i<7 else 10007:5}      1\n"
        table += "SURFACE PATCH DATA\n"
        self.assertIn("710007", table)
        connections(table, "down", 10007)
        with self.assertRaises(ValueError):
            connections(table.replace("710007", "710002"), "down", 10007)

    def test_only_the_displaced_z_field_can_overflow(self):
        rows = faces("up")[:2]
        text = "SURFACE PATCH DATA\n"
        for i, (x, y, z, *values) in enumerate(rows, 1):
            zfield = STARS if z == STARS else f"{z:10.5f}"
            text += (f"{i:5}{x:10.5f}{y:10.5f}{zfield} " + " ".join(map(str, values))).ljust(
                120
            ) + "\n"
        text += "***** DATA CARD NO."
        self.assertEqual(patch_data(text, rows), STARS)
        for bad in (text.replace(STARS, "9999.00000"), text.replace("  -1.00000", STARS)):
            with self.assertRaises(ValueError):
                patch_data(bad, rows)

    def test_unsupported_inputs_and_saved_files_never_reach_native_driver(self):
        with patch("compatibility.patch_join.WRITER", WRITER.replace(b"WG", b"XQ")):
            with self.assertRaises(Guarded):
                preflight()
        for program, data, blob in [
            ("nec81", WRITER, None),
            ("nec2d", WRITER, None),
            ("nec", deck("up"), None),
            ("nec", deck("up"), b"bad"),
            ("nec2dx", WRITER.replace(b"WG", b"XQ"), None),
        ]:
            with self.assertRaises(Guarded):
                invoke(Path(program), Path("."), data, blob)
