"""Offline checks for frozen geometry and transforms after GF."""

import csv
import unittest

from compatibility.fortran.build import sha
from compatibility.lineage.cards import fixed_records
from compatibility.ngf import A, CASES, EVIDENCE, deck, write_deck
from compatibility.ngf.replay import segments


class SavedGeometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with EVIDENCE.open(encoding="ascii", newline="") as file:
            cls.rows = list(csv.DictReader(file, delimiter="\t"))
        cls.primary = {r["case"]: r for r in cls.rows if r["program"] == "nec"}

    def test_paired_inputs_controls_and_results(self):
        self.assertEqual(len(self.rows), 32)
        self.assertEqual(set(self.primary), set(CASES))
        control = {r["case"]: r for r in self.rows if r["program"] == "nec2dx-bz"}
        self.assertEqual(set(control), set(CASES))
        for name, a in self.primary.items():
            base = name.split("_")[0]
            b = control[name]
            ignored = {"program", "file_sha256"}
            self.assertEqual(
                {k: v for k, v in a.items() if k not in ignored},
                {k: v for k, v in b.items() if k not in ignored},
            )
            self.assertEqual(a["input_sha256"], sha(deck(name)))
            self.assertEqual(a["direct_sha256"], sha(deck(name, "direct")))
            self.assertRegex(a["decoded_sha256"], r"^[0-9a-f]{64}$")
            if base == "global":
                self.assertEqual(a["file_sha256"], "-")
                continue
            self.assertEqual(a["writer_sha256"], sha(write_deck(base)))
            self.assertEqual(a["explicit_sha256"], sha(deck(name, "explicit")))
            self.assertNotEqual(a["file_sha256"], b["file_sha256"])

    def test_all_fifteen_extensions_have_full_segment_counts(self):
        for base, saved, flag in [("single", 7, 0), ("mirror", 14, 1), ("radial", 28, -1)]:
            writer = list(fixed_records(write_deck(base)))
            self.assertEqual([r[0] for r in writer[-4:]], ["GE", "FR", "WG", "EN"])
            for op, added in [("gs", 7), ("gm", 7), ("copy", 14), ("gx", 14), ("gr", 28)]:
                name = f"{base}_{op}"
                row = self.primary[name]
                total = saved + added
                fields = ("saved", "saved_flag", "added", "total", "cell", "flag", "drive")
                self.assertEqual(
                    tuple(int(row[k]) for k in fields),
                    (saved, flag, added, total, total, 0, total - 3),
                )
                self.assertEqual(row["file_sha256"], self.primary[f"{base}_gs"]["file_sha256"])
                full = list(fixed_records(deck(name, "direct")))
                extra = list(fixed_records(deck(name, "explicit")))
                self.assertEqual(
                    [r[0] for r in full], ["GW"] * (total // 7) + ["GE", "FR", "EX", "RP", "EN"]
                )
                self.assertEqual(extra[0][:2], ("GF", 1))
                self.assertEqual(extra[1:-3], full[saved // 7 : -4])
                self.assertEqual(extra[-3:], full[-3:])
                self.assertLess(total**2, 4000)

    def test_scaling_the_saved_wire_changes_the_solution(self):
        a, b = (self.primary[name] for name in ("single_gs", "global_gs"))
        for row in (a, b):
            self.assertEqual((row["total"], row["drive"]), ("14", "11"))
        probe = list(fixed_records(deck("single_gs")))
        global_scale = list(fixed_records(deck("global_gs")))
        self.assertEqual(global_scale[4], list(fixed_records(write_deck("single")))[-3])
        self.assertEqual(probe[1:], global_scale[1:4] + global_scale[5:])
        self.assertEqual((a["R_ohm"], a["X_ohm"]), ("51.2313", "-159.317"))
        self.assertEqual((b["R_ohm"], b["X_ohm"]), ("49.1408", "-154.818"))

    def test_gm_starting_on_a_saved_tag_keeps_it_intact(self):
        for op, copies, tags in [("gm", 0, [1, 20]), ("copy", 1, [1, 10, 20])]:
            name = "single_" + op
            gm = list(fixed_records(deck(name)))[2]
            self.assertEqual((gm[0], gm[1], gm[2], gm[-1]), ("GM", 10, copies, 1))
            full = list(fixed_records(deck(name, "direct")))
            self.assertEqual([int(row[1]) for row in full if row[0] == "GW"], tags)
            self.assertEqual(full[-3][:4], ("EX", 0, 20, 4))

    def test_same_probe_needs_the_saved_structure_to_determine_its_feed(self):
        a, b = self.primary["mirror_gr"], self.primary["radial_gr"]
        self.assertEqual(a["input_sha256"], b["input_sha256"])
        self.assertNotEqual(a["file_sha256"], b["file_sha256"])
        self.assertEqual((a["drive"], a["R_ohm"], a["X_ohm"]), ("39", "44.4271", "-163.018"))
        self.assertEqual((b["drive"], b["R_ohm"], b["X_ohm"]), ("53", "52.5455", "-161.302"))

    def test_geometry_reader_rejects_wrong_radius_symmetry_and_missing_trailer(self):
        text = (
            " TOTAL SEGMENTS USED= 7    NO. SEG. IN A SYMMETRIC CELL= 7    SYMMETRY FLAG= 0\n"
            " SEGMENTATION DATA\n"
        )
        for i in range(1, 8):
            text += f" {i} .125 0 {(i-4)/14:.5f} .07143 90 0 .001 {i-1} {i} {(i+1)%8} 1\n"
        text += " ***** DATA CARD NO.  3   EN   0\n RUN TIME =    0.000\n"
        self.assertEqual(len(segments(text, [A], 7, 0)), 7)
        for changed in (
            text.replace(".001", ".002", 1),
            text.replace("FLAG= 0", "FLAG= 1"),
            text.split(" RUN TIME")[0],
        ):
            with self.assertRaises(ValueError):
                segments(changed, [A], 7, 0)
