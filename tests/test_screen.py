import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from experiments.check_reports import check, load_pack, passed
from experiments.reference.cpp_rows import from_deck
from experiments.reference.listing import render
from experiments.reference.models import MODELS, RESULTS, ROOT


class Screening(unittest.TestCase):
    def test_pack_and_executable(self):
        path = MODELS.parent / "antsolve-decks.zip"
        with tempfile.TemporaryDirectory() as temp:
            for style, folder in [("free", MODELS), ("fixed", MODELS.parent / "fixed")]:
                models = load_pack(path, style)
                self.assertEqual(len(models), 64)
                self.assertEqual(models, load_pack(MODELS.parent, style))
                report = render((folder / "phased.nec").read_text(), style)
                target = Path(temp) / "phased.out"
                argv = [
                    sys.executable,
                    "-S",
                    str(ROOT / "experiments/check_reports.py"),
                    str(path),
                    temp,
                    "--style",
                    style,
                    "phased",
                ]
                for payload, exit_code in [
                    (report, 0),
                    (report[:900], 1),
                    (report.replace("ANTENNA INPUT", "WRONG INPUT"), 1),
                ]:
                    target.write_text(payload)
                    result = subprocess.run(argv, cwd=temp, capture_output=True, text=True)
                    self.assertEqual(result.returncode, exit_code, result.stderr)

    def test_alignment(self):
        t = (MODELS / "half.nec").read_text()
        gn, ref = load_pack(MODELS.parent, "free")["half"]
        a, b, c = from_deck(t)

        def text(rows):
            return "\n".join(
                [
                    "ANTENNA INPUT PARAMETERS",
                    *a,
                    "CURRENTS AND LOCATION",
                    *b,
                    "RADIATION PATTERNS",
                    *rows,
                ]
            )

        self.assertTrue(passed(check(text(c), ref, gn)))
        with self.assertRaises(ValueError):
            check(text(c[1:] + c[:1]), ref, gn)
        wrong = list(c)
        wrong[7] = wrong[7][:37] + "    44.00" + wrong[7][46:]
        self.assertFalse(passed(check(text(wrong), ref, gn)))
        a[0] = a[0].replace("8.4820E+01", "4.4820E+01")
        self.assertFalse(passed(check(text(c), ref, gn)))

    def test_decimal_real_fields(self):
        decks = list(MODELS.parent.glob("**/*.nec"))
        self.assertEqual(len(decks), 184)
        for path in decks:
            with self.subTest(path=path):
                for line in path.read_text().splitlines():
                    if line[:2] in ("CM", "CE"):
                        continue
                    self.assertLessEqual(len(line), 80)
                    geometry = line[:2] in ("GW", "GE")
                    if "fixed" in path.relative_to(MODELS.parent).as_posix():
                        start = 10 if geometry else 20
                        numbers = [line[i : i + 10].strip() for i in range(start, len(line), 10)]
                    else:
                        numbers = line.replace(",", " ").split()[3 if geometry else 5 :]
                    for s in numbers:
                        if s:
                            self.assertIn(".", s)

    def test_height_sweep(self):
        from experiments.reference.deck import parse
        from experiments.reference.height_sweep import BASE, cases

        with (RESULTS / "height_sweep.csv").open() as f:
            data = list(csv.DictReader(f))
        self.assertEqual(len(data), 42)
        base = [r for r in data if r["n"] == "21"]
        for name, m in cases():
            for style in ("fixed", "free"):
                deck = (BASE / style / (name + ".nec")).read_text()
                self.assertEqual(deck, m.deck(name, style))
                job = parse(deck, style)
                self.assertEqual(job.ground, m.ground)
                self.assertAlmostEqual(job.wires[0].a[-1], m.wires[0].a[-1], places=6)

        def worst(s, gn, key):
            return max(float(r[key]) for r in s if r["gn"] == str(gn))

        self.assertLess(worst(base, 0, "external_delta_ohm"), 0.07)
        self.assertLess(worst(data, 0, "pynec_vs_study_ohm"), 1e-5)
        self.assertLess(worst(data, 2, "pynec_vs_study_ohm"), 0.81)
        self.assertGreater(worst(base, 2, "external_delta_ohm"), 19)
        self.assertGreater(worst(base, 0, "height_rounding_ohm"), 19)

    def test_endpoint_connections(self):
        from experiments.reference.junctions import create, predict, resolved

        with (RESULTS / "junctions.csv").open() as f:
            data = list(csv.DictReader(f))
        self.assertEqual(len(data), 204)
        counts = {}
        for row in data:
            outcome = row["outcome"]
            counts[outcome] = counts.get(outcome, 0) + 1
            if outcome == "exception":
                self.assertEqual(row["hypothesis"], "ambiguous")
            else:
                self.assertEqual(outcome, row["hypothesis"])
                self.assertLess(float(row["tip_error_m"]), 1e-12)
                self.assertLess(float(row["matrix_rel"]), 1e-8)
                self.assertLess(float(row["current_rel"]), 1e-8)
                self.assertLess(float(row["port_rel"]), 1e-8)
        self.assertEqual(counts, {"joined": 104, "open": 68, "exception": 32})
        self.assertEqual(predict(create([0, 0, 1], 20, 10, False)), "joined")
        self.assertEqual(predict(create([1, 0, 1], 20, 10, False)), "open")
        with self.assertRaises(ValueError):
            resolved(create([0, 0, 1], 20, 15, False))

    def test_compared_rows(self):
        with (RESULTS / "cpp_reports.csv").open() as f:
            reports = list(csv.DictReader(f))
        self.assertEqual(len(reports), 71)
        self.assertEqual(
            {
                (r["port_width"], r["current_width"], r["pattern_width"], r["varied_width"])
                for r in reports
            },
            {("118", "97", "119", "False")},
        )
        core = [r for r in reports if r["family"] == "core"]
        self.assertEqual(len(core), 64)
        for r in core:
            self.assertTrue(
                passed({k[7:]: float(v) for k, v in r.items() if k.startswith("screen_")})
            )
        tested = [r for r in reports if r["gain_max_db"]]
        self.assertEqual(len(tested), 66)
        for r in tested:
            self.assertEqual(r["ports"], r["inputs_equal"])
            self.assertEqual(r["segments"], r["current_numeric_equal"])
            for key in (
                "gain_max_db",
                "major_max_db",
                "minor_max_db",
                "sense_diff",
                "axial_max",
            ):
                self.assertEqual(float(r[key] or 0), 0)
            self.assertLess(float(r["printed_field_rel"]), 1e-7)
            # At either pole of the 32-wire polygon the unrounded tilt
            # sits on a 0.005 degree printing tie. Keep the two differences.
            self.assertLessEqual(float(r["tilt_vs_unrounded_deg"]), 0.00500001)
            self.assertEqual(int(r["tilt_different"]), 2 if r["name"] == "loop_32" else 0)
            self.assertLessEqual(float(r["tilt_max_deg"]), 0.01000001)
        with (RESULTS / "cpp_geometry.csv").open() as f:
            geometry = list(csv.DictReader(f))
        self.assertEqual(len(geometry), 184)
        for style, expected in [("free", [423, 0, 0]), ("fixed", [235, 86, 102])]:
            counts = [
                sum(int(row[k]) for row in geometry if row["style"] == style)
                for k in ("identical", "different", "exception")
            ]
            self.assertEqual(counts, expected)
