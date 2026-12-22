"""The public replay may observe a pattern without modifying the requested actions."""

import csv
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


from experiments.solvers.default import programs
from antsolve.solvers import deck

WIRE = """CE
GW 1 11 -.24 0 .3 .24 0 .3 .001
GE
{ground}FR 0 2 0 0 285 5
EX 0 1 6 0 1
RP 0 5 4 1000 0 0 45 90
EN
"""


class PowerReadout(unittest.TestCase):
    def test_first_drive_and_requested_points(self):
        original = deck._solution
        for ground, points in (("", 40), ("GN 1\n", 24), ("GN 0 0 0 0 13 .005\n", 24)):
            with self.subTest(ground=ground), TemporaryDirectory() as folder:
                data = WIRE.format(ground=ground).encode("ascii")
                path = Path(folder) / "input.nec"
                path.write_bytes(data)
                case = "sample", "dipole", path, sha256(data).hexdigest()
                ordinary = programs.evaluate(*case)
                observed = programs.evaluate(*case, power=True)
                self.assertIs(deck._solution, original)
                self.assertEqual(ordinary[:8], observed[:8])
                self.assertEqual(observed[2:8], (2, 2, points, 0, "", "ok"))
                self.assertEqual(observed[11:], ((int(ground[3]) if ground else -1), 0, ""))
                if ground.startswith("GN 0"):
                    self.assertEqual(observed[8:11], ("", "", ""))
                else:
                    n, first, refined = observed[8:11]
                    self.assertGreaterEqual(n, 16)
                    self.assertLess(abs(float(first) - float(refined)), 1e-8)
                    self.assertLess(abs(float(refined)), 1e-3)
                with self.assertRaisesRegex(ValueError, "archive content changed"):
                    programs.evaluate(*case[:3], "different")


class ArchivedPrograms(unittest.TestCase):
    directory = Path(programs.__file__).with_name("evidence")

    def read(self, name):
        with (self.directory / name).open(encoding="ascii") as file:
            return list(csv.DictReader(file))

    def test_completeness_and_diagnostics(self):
        rows = self.read("programs.csv")
        self.assertEqual(
            [(r["panel"], r["id"]) for r in rows],
            [(group, identity) for group, identity, *_ in programs.programs(Path("."))],
        )
        duplicates = {"xnec2c-71f582bacaccfa0f", "xnec2c-39eea34ab598c594"}
        self.assertEqual({r["id"] for r in rows if r["status"] != "ok"}, duplicates)
        self.assertEqual(sum(int(r["completed"]) for r in rows), 3518)
        self.assertEqual(sum(int(r["points"]) for r in rows), 4984652)
        self.assertEqual(sum(bool(r["warnings"]) for r in rows), 31)
        for row in rows:
            with self.subTest(identity=row["id"]):
                if row["id"] in duplicates:
                    self.assertEqual((row["status"], row["completed"]), ("Unsupported", "0"))
                    continue
                self.assertEqual(row["completed"], row["actions"])
                self.assertEqual(row["nonpositive"], "0")
                self.assertEqual(bool(row["refined_error"]), row["first_ground"] in ("-1", "1"))
                if int(row["patches"]):
                    self.assertGreater(float(row["area_residual"]), 0.04)
                    self.assertEqual(row["warnings"], "AccuracyWarning")

    def test_power_and_frequency_order(self):
        rows = {r["id"]: r for r in self.read("programs.csv") if r["order"]}
        self.assertEqual(len(rows), 149)
        self.assertEqual(sum(not r["warnings"] for r in rows.values()), 121)
        large = []
        for row in rows.values():
            signed = float(row["refined_error"])
            self.assertLess(abs(signed - float(row["power_error"])), 2.2e-7)
            if abs(signed) > 0.01:
                self.assertEqual(row["warnings"], "AccuracyWarning")
                large.append(row)
            if not row["warnings"]:
                self.assertLess(abs(signed), 0.005)
        self.assertEqual(len(large), 10)
        wire = [r["id"] for r in large if not int(r["patches"])]
        self.assertEqual(wire, ["xnec2c-f0165dd9d9ade3bf"])
        corrected = self.read("frequency.csv")
        self.assertEqual(len({r["id"] for r in corrected}), 8)
        self.assertIn(wire[0], {r["id"] for r in corrected})
        for r in corrected:
            original = rows[r["id"]]
            self.assertEqual(original["warnings"], "AccuracyWarning")
            self.assertEqual(r["actions"], original["actions"])
            self.assertEqual(r["nonpositive"], "0")
            self.assertLess(abs(float(r["refined_error"])), 2.1e-4)
