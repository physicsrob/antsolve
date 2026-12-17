"""Integrity and method tests. There is deliberately no acceptance test of a solver here."""

from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile
import unittest

from compatibility.validation import protocol as p
from compatibility.validation import score as s


class ProbeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = s.read_rows(s.ARCHIVE)
        cls.summary = s.score(cls.raw)

    def test_capture_identity(self):
        meta = json.loads((s.ARCHIVE.parent / "run.json").read_text())
        self.assertEqual(meta["pynec.csv"], hashlib.sha256(s.ARCHIVE.read_bytes()).hexdigest())
        self.assertEqual(len(self.raw), len(set(t.name for t in p.trials())))
        self.assertEqual(
            Counter(t.family for t in self.raw),
            {"line": 144, "loop": 33, "feed": 42, "taper": 16},
        )

    def test_archived_fortran_signals(self):
        native = s.ARCHIVE.with_name("nec2d.csv")
        rows = s.read_rows(native)
        meta = json.loads(native.with_suffix(".json").read_text())
        self.assertEqual(meta[native.name], hashlib.sha256(native.read_bytes()).hexdigest())
        self.assertEqual(rows.keys(), self.raw.keys())
        by_name = {t.name: row for t, row in rows.items()}
        printed = meta["printed_efficiency_percent"]
        self.assertEqual(printed.keys(), {t.name for t in rows if t.needs_gain})
        high = "taper_1_1_high_al_thin_0"
        self.assertAlmostEqual(printed[high], 99.68)
        self.assertGreater(by_name[high]["power_05deg"], 1.78)
        report = s.score(rows)
        self.assertEqual(sum(x["R_negative"] for x in report["loop"]), 4)
        self.assertEqual(sum(x["X_noninductive"] for x in report["loop"]), 6)
        line = [x for x in report["line"] if x["mesh"] == 401 and x["spacing_diameters"] == 1.1]
        self.assertEqual(len(line), 2)
        self.assertTrue(all(x["error_rel"] > 0.98 for x in line))
        shifted = meta["translated_loop_R_X_ohm"]
        self.assertEqual(shifted.keys(), {t.name for t in rows if t.family == "loop"})
        errors = [
            abs(shifted[t.name][1] / r["X_ohm"] - 1)
            for t, r in rows.items()
            if t.family == "loop" and t.ratio >= 0.01
        ]
        self.assertLess(max(errors), 0.00005)
        case = "loop_88_0.0002_pec_0"
        self.assertLess(by_name[case]["X_ohm"], -300)
        self.assertGreater(shifted[case][1], 100)

    def test_corrupt_records_do_not_disappear(self):
        with s.ARCHIVE.open(newline="") as f:
            rows = list(csv.reader(f))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "changed.csv"
            for col, value in ((1, "100"), (1, ""), (2, "1"), (3, "nan"), (5, ""), (9, "1")):
                with self.subTest(col=col, value=value), self.assertRaises(ValueError):
                    head = rows[1].copy()
                    head[col] = value
                    with path.open("w", newline="") as f:
                        csv.writer(f).writerows([rows[0], head, *rows[2:]])
                    s.read_rows(path)
            for altered in [rows[:-1], rows + [rows[1]]]:
                with path.open("w", newline="") as f:
                    csv.writer(f).writerows(altered)
                with self.assertRaises(ValueError):
                    s.read_rows(path)

    def test_ideal_line_sign_normalization_and_frequency_units(self):
        self.assertAlmostEqual(p.ideal_line_ohm(math.cosh(1)), 120)
        with self.assertRaises(ValueError):
            p.ideal_line_ohm(1)
        for step in p.LINE_STEPS_PPM:
            y = 1j * math.tan(10 * math.pi * step / 1e6) / 120
            port, common = p.line_from_ports(1 / y, 1 / y)
            self.assertAlmostEqual(common, 0)
            self.assertAlmostEqual(port, y)
            self.assertLess(abs(p.line_from_slope(-port, port, step) / 120 - 1), 0.00034)
            with self.assertRaises(ValueError):
                p.line_from_slope(port, -port, step)
        with self.assertRaises(ValueError):
            p.line_from_ports(100, -100)

    def test_archived_line_signal_survives_step_and_mesh_refinement(self):
        line = self.summary["line"]
        self.assertEqual(len(line), 24)
        self.assertLess(max(r["step_change_rel"] for r in line), 1e-4)
        self.assertLess(max(r["common_mode_max"] for r in line), 1e-8)
        for r in line:
            if r["mesh"] == 401:
                self.assertLess(r["mesh_change_rel"], 0.01)
                if r["spacing_diameters"] == 1.1:
                    self.assertGreater(r["error_rel"], 0.98)
                elif r["spacing_diameters"] == 10:
                    self.assertLess(abs(r["error_rel"]), 0.001)

    def test_integrated_gain_and_loss_interpretation(self):
        cases = {r["case"]: r for r in self.summary["feed"] + self.summary["taper"]}
        self.assertLess(max(r["coarse_change_abs"] for r in cases.values()), 3e-8)
        self.assertLess(cases["feed_50_1_1_0"]["imbalance_abs"], 0.001)
        self.assertGreater(cases["feed_50_0.1_1_0"]["ratio"], 1.20)
        self.assertGreater(cases["taper_1_1_high_al_thin_0"]["ratio"], 1.77)
        # Losses may take the integral below unity. A lossless model may not.
        row = dict(R_ohm=100, X_ohm=0, power_05deg=0.8, power_1deg=0.8, power_2deg=0.8)
        for loss, imbalance in [("al", 0.0), ("pec", 0.2)]:
            t = p.Trial("taper", 1, 1, f"low_{loss}_thin")
            self.assertAlmostEqual(s.power_metrics(t, row)["imbalance_abs"], imbalance)

    def test_loop_reference_and_resolution_floor(self):
        self.assertAlmostEqual(p.small_loop_ohm(4, 1), 320 * math.pi**4 / 256)
        self.assertAlmostEqual(p.small_loop_ohm(22, 0.02) / p.small_loop_ohm(22, 0.01), 16)
        loops = {r["case"]: r for r in self.summary["loop"]}
        self.assertLess(abs(loops["loop_22_0.01_pec_0"]["error_rel"]), 0.001)
        self.assertIsNone(loops["loop_22_0.0001_pec_0"]["error_rel"])
        self.assertTrue(any(r["R_negative"] for r in loops.values()))
        self.assertTrue(any(r["X_noninductive"] for r in loops.values()))

    def test_measurement_is_a_relative_gain(self):
        errors = s.nbs()
        self.assertEqual(len(errors), 6)
        self.assertAlmostEqual(errors[3]["H_deg"], 16.06236, places=4)
        with s.NBS.open(newline="") as f:
            rows = [r for r in csv.DictReader(f) if r["scenario"] == "nominal"]
        for r in rows:
            r["NBS_dBd"] = "999"  # ignore a corrupted expectation in the candidate
            for key in ("antenna_dBi", "reference_dBi"):
                r[key] = float(r[key]) + 3
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "nbs.csv"
            with path.open("w", newline="") as f:
                writer = csv.DictWriter(f, rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
            self.assertAlmostEqual(s.nbs(path)[3]["gain_db"], errors[3]["gain_db"])

    def test_box_admittance_conversion_and_location(self):
        with (s.ARCHIVE.parent / "box.csv").open(newline="") as f:
            refs = list(csv.DictReader(f))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "box.csv"
            with path.open("w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["position", "frequency_mhz", "R_ohm", "X_ohm"])
                for row in refs:
                    z = 1000 / complex(float(row["G_mS_approx"]), float(row["B_mS_approx"]))
                    writer.writerow([row["position"], row["frequency_mhz"], z.real, z.imag])
            errors = s.box_errors(path)
            self.assertEqual(len(errors), 16)
            for e in errors:
                self.assertLess(math.hypot(e["G_error_mS"], e["B_error_mS"]), 1e-10)
            path.write_text(path.read_text().replace("center", "corner", 1))
            with self.assertRaises(ValueError):
                s.box_errors(path)

    def test_frozen_wait_control(self):
        data = json.loads((s.ARCHIVE.parent / "wait.json").read_text())
        for key in ("primary_eq_2", "primary_eq_4", "primary_eq_5"):
            self.assertAlmostEqual(data[key], 9.061342791445, places=10)
        self.assertGreater(data["primary_control_wrong_parameter"] - data["primary_eq_2"], 0.34)
        for i, value in [(0, 177.2), (-1, 176.7)]:
            pt = data["points"][i]
            self.assertAlmostEqual(pt["X_control_wrong_parameter_ohm"], value, places=1)
            self.assertGreater(value - pt["X_ohm"], 6.4)
