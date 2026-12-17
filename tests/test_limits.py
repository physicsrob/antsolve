"""Offline checks for legacy table boundaries and native preflight."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.limits import CAPACITY, PROFILES, cases, input_bytes, replay


class Limits(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with replay.REFERENCE.open(encoding="ascii") as f:
            data = list(csv.DictReader(f, delimiter="\t"))
        cls.rows = {(row["program"], row["case"]): row for row in data}
        if len(data) != len(cls.rows):
            raise ValueError("duplicate table observation")

    def test_exact_inputs(self):
        seen = set()
        for program, profile in PROFILES.items():
            for name, controls in cases(program):
                key = (program, name)
                self.assertNotIn(key, seen)
                seen.add(key)
                r = self.rows[key]
                deck = input_bytes(program, controls)
                self.assertEqual(sha(deck), r["input_sha256"])
                if name == "sweep41_1":
                    self.assertEqual(r["outcome"], "guarded")
                    self.assertEqual(r["sent_sha256"], "-")
                    with self.assertRaisesRegex(driver.Guarded, "40 safe"):
                        driver.prepare(deck, profile)
                else:
                    actual, _ = driver.prepare(deck, profile)
                    self.assertEqual(sha(actual), r["sent_sha256"])
                    self.assertEqual(len(r["listing_sha256"]), 64)
        self.assertEqual(seen, set(self.rows))
        for case, filename in (("fractional", "fractional.nec"), ("two_cuts", "two-cuts.nec")):
            self.assertEqual(
                sha(replay.REFERENCE.with_name(filename).read_bytes()),
                self.rows["nec", case]["sent_sha256"],
            )

    def test_sweep_guard_before_subprocess(self):
        with TemporaryDirectory() as work, patch.object(driver, "invoke") as launch:
            root = Path(work)
            for p, profile in PROFILES.items():
                for ex in (0, 5):
                    for trigger in ("RP 0 2 1 1000 20 0 10", "XQ"):
                        data = input_bytes(p, [f"EX {ex} 1 4 11 1", "FR 0 41 0 0 250 1", trigger])
                        with self.assertRaisesRegex(driver.Guarded, "normalized sweep"):
                            driver.execute(root, root / p, profile, data)
            launch.assert_not_called()
            self.assertEqual(list(root.iterdir()), [])

    def test_flags_and_sweep_lifetime(self):
        for p, profile in PROFILES.items():
            # I4=10 asks for asymmetry only. A following FR supersedes a pending sweep.
            for controls in (
                ["FR 0 41 0 0 250 1", "EX 0 1 4 10 1", "XQ"],
                ["FR 0 51 0 0 250 1", "FR 0 2 0 0 250 1", "EX 0 1 4 1 1", "XQ"],
                ["FR 0 41 0 0 250 1", "EX 0 1 4 0 1", "XQ", "EX 0 1 4 1 1", "XQ"],
            ):
                driver.prepare(input_bytes(p, controls), profile)
            with self.assertRaisesRegex(driver.Guarded, "normalized sweep"):
                driver.prepare(
                    input_bytes(p, ["EX 0 1 4 1 1", "XQ", "FR 0 41 0 0 250 1", "XQ"]), profile
                )

    def test_sun4_storage_argument(self):
        bad = input_bytes("nec81", ["XQ"], ge="GE 0 0 8192")
        for profile in (driver.FIXED, driver.CONTROL):
            with self.assertRaisesRegex(driver.Guarded, "storage constant"):
                driver.prepare(bad, profile)
        driver.prepare(input_bytes("nec81", ["XQ"], ge="GE 0 0 0"), driver.FIXED)
        self.assertEqual(driver.prepare(bad, driver.I3)[0], bad)

    def test_truncated_gain_skips_the_strongest_cut(self):
        for p, n in CAPACITY.items():
            r = self.rows[p, "two_cuts"]
            self.assertEqual((int(r["ordinary"]), int(r["normalized"])), (2 * n, n))
            self.assertEqual((r["peak"], r["factor"], r["truncation"]), ("2.14", "-9.15", "0"))
            for k in (600, 601, 1200, 1201):
                self.assertEqual(int(self.rows[p, f"rp{k}"]["normalized"]), min(n, k))

    def test_angle_disagreement_and_reading_order(self):
        for p in PROFILES:
            self.assertEqual(int(self.rows[p, "fractional"]["angle_changes"]), int(p != "nec81"))
        self.assertEqual(self.rows["nec2dx", "two_cuts"]["angle_changes"], "260")
        data = [["1", "a", "b", "3", "c", "d", "5", "e", "f"], ["2", "g", "h", "4", "i", "j"]]
        self.assertEqual([v[0] for v in replay.normalized_points(data)], list("12345"))
        with self.assertRaises(ValueError):
            replay.normalized_points(data[::-1])

    def test_receiving_and_port_normalization(self):
        for p in PROFILES:
            r = self.rows[p, "receive201"]
            self.assertEqual((r["ordinary"], r["normalized"], r["truncation"]), ("201", "200", "1"))
            self.assertEqual(r["outcome"], "nonfinite" if p == "nec81" else "finite")
            if p != "nec81":
                self.assertEqual((r["peak"], r["factor"]), ("3.2834E-03", "3.2773E-03"))
            self.assertEqual(self.rows[p, "sweep41_0"]["ordinary"], "41")
            self.assertEqual(self.rows[p, "explicit_ohms"]["nonfinite"], "0")
        self.assertEqual(self.rows["nec81", "sweep40_1"]["nonfinite"], "40")
        self.assertEqual(self.rows["nec81", "explicit_ohms"]["admittance_factor"], "2.00000E-02")
