"""Keep original bytes, report fidelity and numerical differences independent."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility.__main__ import main
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.fortran.pilot import listing_hash
from compatibility.printed_candidate import trials, rows, replay
from compatibility.program import parse_program, Unsupported
from compatibility.reports import read_report, compare_reports
from compatibility.writer import archived_listing, render, _load_row


class PrintedCandidate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = rows("printed_candidate/results.tsv")
        cls.trials = list(trials())
        cls.by_id = {(t.case.family, t.case.name): t for t in cls.trials}

    def test_inventory_and_original_bytes(self):
        self.assertEqual(len(self.by_id), len(self.trials))
        ids = [(r["family"], r["name"]) for r in rows("contracts/inventory.tsv")]
        self.assertEqual(len(ids), 150)
        self.assertCountEqual(ids, list(self.by_id))
        for r, t in zip(self.table, self.trials, strict=True):
            c = t.case
            self.assertEqual(
                (r["family"], r["name"], r["input_sha256"]), (c.family, c.name, sha(c.data))
            )
            if t.guard:
                self.assertEqual(
                    (r["note"], r["reference_hash"], r["candidate"]), (t.guard, "-", "not_run")
                )
            else:
                self.assertEqual(r["reference"], "completed")
                if t.report:
                    self.assertEqual(r["reference_hash"], t.fingerprint)
                else:
                    self.assertEqual((t.source, c.family), ("control", "control"))
                if r["candidate"] == "Unsupported":
                    with self.assertRaises(Unsupported) as err:
                        parse_program(c.data, "fixed-bz")
                    self.assertEqual(r["note"], str(err.exception))
                    self.assertEqual(
                        (r["layout"], r["printed_fields"], r["candidate_hash"]), ("-", "-", "-")
                    )
                else:
                    parse_program(c.data, "fixed-bz")
                    self.assertEqual(r["candidate"], "completed")

    def test_direct_evidence(self):
        self.assertEqual(
            Counter(r["candidate"] for r in self.table),
            {"completed": 106, "Unsupported": 35, "not_run": 9},
        )
        pairs = [r for r in self.table if r["candidate"] == "completed"]
        self.assertEqual(
            Counter(r["layout"] for r in pairs), {"matched": 95, "missing_storage": 11}
        )
        for k, expected in dict(
            printed_fields=2967634,
            different_fields=703306,
            tables=797,
            feeds=142,
            directions=238698,
            changed_total_gains=14022,
            timers=15,
        ).items():
            self.assertEqual(sum(int(r[k]) for r in pairs), expected)
        for r in pairs:
            self.assertEqual(r["layout"] == "matched", r["storage"] == "memory")
            self.assertEqual(r["width_differences"], "0")
            self.assertGreater(int(r["different_fields"]), 0)
            self.assertGreater(float(r["max_port_ohm"]), 0)

    def test_comment_columns_and_profiles(self):
        for r in rows("printed_candidate/comments.tsv"):
            p = r["program"]
            data, _ = driver.prepare(replay.comments(p), replay.PROFILES[p])
            self.assertEqual(sha(data), r["input_sha256"])
            sun = p == "nec81"
            dialect = "fixed-bz" if p == "nec" else "fixed81" if sun else "free"
            layout = "nec1981" if p == "nec" else "nec81" if sun else "nec2d"
            text = render(data, dialect, layout=layout)
            self.assertEqual(text.count("NUMERICAL ELECTROMAGNETICS CODE (Antsolve)"), 1)
            self.assertEqual(listing_hash(archived_listing(text)), r["candidate_hash"])
            lines = text.splitlines()
            self.assertEqual(lines[4], " " * 33 + "*" * (45 if layout == "nec2d" else 36))
            self.assertEqual(lines[8], lines[4])
            for i, line in enumerate(lines[16:23]):
                self.assertEqual(len(line), 103 if p == "nec" else 101)
                self.assertTrue(line.endswith(str(i) + ("YZ" if p == "nec" else "")))
            damaged = text.replace("Record 4", "Record 5")
            with self.assertRaisesRegex(ValueError, "layout"):
                compare_reports(read_report(damaged), read_report(text))

    def test_loading_labels(self):
        for k, label in ((0, "SERIES"), (5, "WIRE")):
            data = (k, 1, 2, 3, 10, 0, 0)
            for profile in ("nec2d", "nec81"):
                line = _load_row(data, profile)
                self.assertEqual(len(line), 110)
                self.assertEqual(line[-8:].strip(), label)
            self.assertEqual(_load_row(data, "nec1981"), _load_row(data, "nec2d") + "  ")

    def test_storage_exceptions_have_exact_counts_and_shape(self):
        declaration = " MATRIX FILE STORAGE -  NO. BLOCKS=    4 COLUMNS PER BLOCK=   22 COLUMNS IN LAST BLOCK=   22\n\n\n"
        factor = " CP TIME TAKEN FOR FACTORIZATION =  1.33600E-03\n"
        timing = "\n\n\n" + " " * 32 + "- - - MATRIX TIMING - - -\n"
        text = declaration + "payload\n" + factor + timing
        plan = (4, 22, 22)
        self.assertEqual(replay.without_storage(text, plan, 1), ("payload\n" + timing, 1))
        for wrong in (
            text + text,
            text.replace("   22", "   21"),
            text.replace("E-03", "x-03"),
            text.replace("payload\n" + factor, factor + "payload\n"),
        ):
            with self.assertRaises(ValueError):
                replay.without_storage(wrong, plan, 1)
        with self.assertRaises(ValueError):
            replay.without_storage(text, (), 1)
        self.assertEqual(replay.without_storage("payload\n", (), 1), ("payload\n", 0))

    def test_1981_batch_listing_and_repeated_jobs(self):
        deck = self.by_id["control", "next_job"].case.data
        row = next(r for r in self.table if r["name"] == "next_job")
        with TemporaryDirectory() as d:
            source, output = Path(d) / "case.nec", Path(d) / "candidate.out"
            source.write_bytes(deck)
            main(["--dialect", "fixed-bz", "--layout", "nec1981", "-o", str(output), str(source)])
            text = output.read_text("ascii")
        self.assertEqual(text.count("NUMERICAL ELECTROMAGNETICS CODE (Antsolve)"), 2)
        self.assertEqual(listing_hash(archived_listing(text)), row["candidate_hash"])
