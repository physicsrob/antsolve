"""Offline checks of the zero-tag GM experiment."""

import csv
import json
from pathlib import Path
import tempfile
import unittest

from compatibility.changes import replay
from compatibility.fortran.build import sha
from compatibility.lineage.cards import fixed_records


def rows():
    with replay.EVIDENCE.open(encoding="ascii", newline="") as file:
        return {(r["case"], r["program"]): r for r in csv.DictReader(file, delimiter="\t")}


class MoveTags(unittest.TestCase):
    def test_identical_fixed_input_and_untagged_geometry_per_pair(self):
        evidence = rows()
        self.assertEqual(len(evidence), 16)
        self.assertEqual(replay.PRIMARY.read_bytes(), replay.deck())
        for name, deck in replay.cases():
            cards = list(fixed_records(deck))
            self.assertEqual([card[0] for card in cards[-4:]], ["GE", "EX", "XQ", "EN"])
            self.assertEqual(cards[1][0], "GM")
            self.assertEqual(float(cards[1][6]), 0.35)
            a, b = evidence[name, "nec"], evidence[name, "nec2dx-bz"]
            self.assertEqual(a["input_sha256"], sha(deck))
            self.assertEqual(b["input_sha256"], sha(deck))
            self.assertEqual(a["geometry_sha256"], b["geometry_sha256"])
            self.assertEqual((a["status"], b["status"]), ("0", "0"))

    def test_same_selector_drives_two_different_wires(self):
        records = rows()
        a, b = records["copy", "nec"], records["copy", "nec2dx-bz"]

        def source(row):
            return tuple(
                row[k] for k in ("wire_tags", "feed_tag", "segment", "x_m", "R_ohm", "X_ohm")
            )

        self.assertEqual(source(a), ("0,7,7", "7", "11", "0.35", "110.789", "46.7252"))
        self.assertEqual(source(b), ("0,0,7", "7", "18", "0.9", "43.2299", "-149.792"))
        self.assertNotEqual(a["currents_sha256"], b["currents_sha256"])

    def test_absolute_and_tag_controls(self):
        evidence = rows()
        for control, choice, tag in [
            ("absolute11", "nec", None),
            ("absolute18", "nec2dx-bz", None),
            ("nonzero_tag", "nec", "1,7,7"),
            ("zero_increment", "nec2dx-bz", "0,0,7"),
        ]:
            for program in ("nec", "nec2dx-bz"):
                row = evidence[control, program]
                self.assertEqual(row["wire_tags"], tag or evidence["copy", program]["wire_tags"])
                for field in (
                    "segment",
                    "x_m",
                    "R_ohm",
                    "X_ohm",
                    "geometry_sha256",
                    "currents_sha256",
                ):
                    self.assertEqual(row[field], evidence["copy", choice][field])

    def test_move_repetition_and_zero_exit_failure(self):
        evidence = rows()
        for case, expected in [
            ("in_place", [("7,7", "4"), ("0,7", "11")]),
            ("twice", [("0,7,14,14", "18"), ("0,0,0,14", "25")]),
            ("no_last", [("0,7", "11"), ("0,0", "-")]),
        ]:
            for p, pair in zip(("nec", "nec2dx-bz"), expected, strict=True):
                row = evidence[case, p]
                self.assertEqual((row["wire_tags"], row["segment"]), pair)
        failed = [k for k, v in evidence.items() if v["outcome"] != "solved"]
        self.assertEqual(failed, [("no_last", "nec2dx-bz")])
        self.assertEqual(evidence[failed[0]]["outcome"], "missing_tag")
        self.assertEqual(evidence[failed[0]]["currents_sha256"], "-")

    def test_partial_report_is_not_an_ordinary_stop(self):
        geometry = "".join(f" {k} 0 0 0 .1 90 0 .001 0 {k} 0 0\n" for k in range(1, 8))
        partial = f"SEGMENTATION DATA\n{geometry} ***** DATA CARD NO.  1   EX\n"
        with self.assertRaises(ValueError):
            replay.summarize(partial)
        failed = partial + "NO SEGMENT HAS AN ITAG OF   7\n"
        self.assertEqual(replay.summarize(failed)["outcome"], "missing_tag")
        with self.assertRaises(ValueError):
            replay.summarize(failed.replace(" 3 0 0 0", " 4 0 0 0", 1))

    def test_both_executables_checked_before_launch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            nec = root / "nec"
            control = root / "build/nec2dx-bz/nec2dx-bz"
            control.parent.mkdir(parents=True)
            (root / "evidence").mkdir()
            manifest = {"executables": {"nec": {"sha256": sha(b"n")}}}
            readers = {"readers": {"nec2dx-bz": {"binary_sha256": sha(b"x")}}}
            (root / "build.json").write_text(json.dumps(manifest))
            (root / "evidence/build.json").write_text(json.dumps(readers))
            for n, x in [(b"N", b"x"), (b"n", b"X")]:
                nec.write_bytes(n)
                control.write_bytes(x)
                with self.assertRaisesRegex(ValueError, "unexpected executable"):
                    replay.replay(root, control, root / "runs")
                self.assertFalse((root / "runs").exists())
