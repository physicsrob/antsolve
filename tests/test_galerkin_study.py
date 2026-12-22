"""Check the experiment schedule, published counterexamples and live calculations."""

import csv
import math
from pathlib import Path
import unittest

import torch

from experiments.galerkin import checks, compare, meshes, run, sensitivity
from experiments.galerkin.compare import Key, change, read, records, z
from experiments.galerkin.meshes import F0, WIDTH
from antsolve.kernels import Plan

ROOT = Path(__file__).resolve().parents[1]


def slope(row):
    return complex(float(row["dr_ohm_m"]), float(row["dx_ohm_m"]))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = records("primary", "graded")
        cls.refs = compare.references()
        cls.samples = list(meshes.cases()) + list(meshes.graded())

    def test_schedule_geometry_and_observable_identities(self):
        expected = {Key(*s.key, m) for s in self.samples for m in run.methods(s)}
        self.assertEqual((len(self.samples), len(expected)), (228, 830))
        self.assertEqual(expected, set(self.rows))
        widths = {"bend": 0.025, "doublet": 0.1, "feeder50": 0.05, "feeder100": 0.1}
        for sample in self.samples:
            plan = Plan(sample.model)
            g = plan.geometry()
            width = widths.get(sample.case, WIDTH)
            drive = g.length[plan.feeds] * g.wavelength
            torch.testing.assert_close(
                plan.voltage[plan.feeds].real, drive / width, atol=1e-14, rtol=1e-13
            )
            self.assertEqual(plan.voltage.abs().count_nonzero().item(), sample.parts)
            self.assertLess(abs(plan.voltage.sum() - 1).item(), 1e-14)
            if sample.case in ("dipole", "graded", "pair"):
                self.assertEqual(
                    plan.n, (2 * sample.count + sample.parts) * (2 if sample.case == "pair" else 1)
                )
                axis = 0 if sample.case == "pair" else 2
                points = g.center[plan.feeds] * g.wavelength
                self.assertAlmostEqual(float(points[0, axis] - drive[0] / 2), -WIDTH / 2)
                self.assertAlmostEqual(float(points[-1, axis] + drive[-1] / 2), WIDTH / 2)
                self.assertAlmostEqual(
                    float(g.length.sum() * g.wavelength), 1 if sample.case == "pair" else 0.5
                )
            for m in run.methods(sample):
                key = Key(*sample.key, m)
                row = self.rows[key]
                self.assertTrue(
                    all(
                        math.isfinite(float(v))
                        for k, v in row.items()
                        if k not in ("case", "move", "method")
                    ),
                    key,
                )
                self.assertEqual(int(row["segments"]), plan.n)
                wires = 2 if key.case in ("parallel_lines", "pair") else 1
                self.assertEqual(
                    int(row["unknowns"]), plan.n - (wires if m in ("linear", "tube") else 0)
                )
                self.assertAlmostEqual(float(row["width_m"]), width, places=12)
                self.assertLess(float(row["solve_rel"]), 1e-9)
                if m in ("galerkin", "tube", "linear"):
                    self.assertLess(float(row["asymmetry"]), 1e-9)
                far = float(row["radiated_w"])
                accepted = float(row["accepted_w"])
                self.assertGreater(accepted, 0)
                self.assertLess(abs(far - float(row["radiated12_w"])) / accepted, 2e-12)
                for prefix, pin in [("", accepted), ("center_", float(row["center_w"]))]:
                    self.assertAlmostEqual((1 / z(row, prefix)).real / (2 * pin), 1, places=10)
                    self.assertAlmostEqual(
                        float(row[prefix + "defect_pp"]), 100 * (far / pin - 1), places=7
                    )
                for angle in (90, 45):
                    power = sum(
                        float(row[f"{component}{angle}_{part}_v"]) ** 2
                        for component in ("theta", "phi")
                        for part in ("real", "imag")
                    )
                    gain = 2 * math.pi * power / (376.73 * accepted)
                    self.assertAlmostEqual(
                        float(row[f"gain{angle}_dbi"]), 10 * math.log10(gain), places=9
                    )

    def test_reproduces_previous_historical_experiments(self):
        def historical(n, move="uniform"):
            return z(self.rows[Key("dipole", F0, n, 3, move, "legacy")], "center_")

        self.assertAlmostEqual(change(historical(24), historical(32)), 0.01816835, places=7)
        self.assertAlmostEqual(change(historical(24), historical(37)), 0.02618094, places=7)
        self.assertAlmostEqual(
            change(historical(24), historical(24, "drive")), 0.03333108, places=7
        )
        with (ROOT / "compatibility/validation/mesh/evidence/drive.csv").open() as old:
            count = 0
            for row in csv.DictReader(old):
                if row["drive"] == "narrow" or row["case"] == "yagi":
                    continue
                name = row["case"]
                hz = 7_100_000 if name == "doublet" else F0
                factor = int(row["factor"])
                parts = 1 if row["drive"] == "single" else factor
                result = self.rows[Key(name, hz, factor, parts, "uniform", "legacy")]
                expected = complex(float(row["R_ohm"]), float(row["X_ohm"]))
                self.assertLess(abs(z(result, "center_") - expected), 1e-7)
                self.assertAlmostEqual(
                    float(result["center_defect_pp"]), float(row["defect_pp"]), places=5
                )
                count += 1
            self.assertEqual(count, 28)
        stress = self.rows[Key("feeder50", 7_100_000, 1, 1, "uniform", "legacy")]
        self.assertAlmostEqual(float(stress["center_defect_pp"]), 62.066916, places=5)
        with (ROOT / "compatibility/validation/evidence/ladder.csv").open() as old:
            doublet = next(row for row in csv.DictReader(old) if row["case"] == "5cm-5-7")
        for column in ("pct_1981", "pct_dx"):
            self.assertEqual(float(doublet[column]), 162.072)
        self.assertAlmostEqual(
            100 + float(stress["center_defect_pp"]), float(doublet["pct_24"]), places=5
        )

    def test_registered_comparisons_and_stable_bias(self):
        screen = list(compare.screen(self.rows, self.refs))
        self.assertEqual([s["hz"] for s in screen], list(meshes.FREQUENCIES))
        self.assertTrue(all(s["meets"] for s in screen))
        larger_reactance_error = []
        for s in screen:
            hz = s["hz"]
            resolution = 0.001 if hz <= F0 else 0.03
            self.assertGreater(s["center_error_ohm"] - s["galerkin_error_ohm"], 10 * resolution)
            fine = z(self.rows[Key("dipole", hz, 128, 12, "uniform", "galerkin")])
            point = z(self.rows[Key("dipole", hz, 128, 12, "uniform", "center")])
            target = z(self.refs["single", hz])
            self.assertGreater(abs(fine - target), s["galerkin_error_ohm"])
            self.assertGreater(abs(fine - target), abs(point - target))

            def reactance_error(method):
                return abs(
                    z(self.rows[Key("dipole", hz, 24, 3, "uniform", method)]).imag - target.imag
                )

            if reactance_error("galerkin") > reactance_error("center"):
                larger_reactance_error.append(hz)
        self.assertEqual(larger_reactance_error, [285_000_000, F0, 550_000_000, 575_000_000])
        errors = list(compare.errors(self.rows, self.refs))
        self.assertEqual(len(errors), 646)
        for family in ("graded", "pair"):
            group = [
                e
                for e in errors
                if e["case"] == family and e["count"] == 128 and e["move"] == "tips"
            ]
            actual = [e for e in group if e["method"] == "tube"]
            self.assertEqual(len(actual), 7 if family == "graded" else 1)
            self.assertLess(max(e["z_error_pct"] for e in actual), 0.08)
            self.assertLess(max(e["e45_error_pct"] for e in actual), 0.12)
            self.assertGreater(max(e["z_error_pct"] for e in group if e["method"] == "linear"), 4)

    def test_power_can_hide_error(self):
        coarse = next(
            d
            for d in read("reference")
            if d["frequency_hz"] == "550000000" and d["modes"] == "8" and d["study"] == "basis"
        )
        target = self.refs["single", 550_000_000]
        self.assertLess(abs(float(coarse["accepted_w"]) / float(coarse["radiated_w"]) - 1), 1e-12)
        self.assertGreater(z(coarse).imag, 360)
        self.assertLess(z(target).imag, -39)
        self.assertGreater(abs(z(coarse) - z(target)), 410)
        for case, n in (("feeder50", 1), ("feeder100", 2)):

            def at(m, k=n, move="uniform"):
                return self.rows[Key(case, 7_100_000, k, 1, move, m)]

            self.assertLess(abs(float(at("galerkin")["defect_pp"])), 1e-6)
            self.assertGreater(float(at("center")["defect_pp"]), 22)
            for move in ("arms", "shack", "both"):
                self.assertLess(
                    change(z(at("galerkin")), z(at("galerkin", move=move))),
                    change(z(at("center")), z(at("center", move=move))) / 10,
                )

    def test_integration_checks(self):
        refined = records("quadrature")
        expected = set()
        for s in self.samples:
            if run.selected(s):
                methods = set(run.methods(s)) - {"legacy"}
                if s.straight:
                    methods.add("reduced")
                expected.update(Key(*s.key, m) for m in methods)
        self.assertEqual(set(refined), expected)
        for k, row in refined.items():
            original = self.rows[k._replace(method="linear") if k.method == "reduced" else k]
            self.assertLess(abs(z(row) - z(original)), 1e-6, k)
            for col in row:
                if col.endswith("_v"):
                    self.assertLess(abs(float(row[col]) - float(original[col])), 1e-8, k)
        probe = records("probes")
        self.assertEqual(
            set(probe), {Key(*s.key, m) for s in checks.probe_cases() for m in run.methods(s)}
        )
        for row in probe.values():
            self.assertLess(float(row["max_order_delta_v_m"]), 1e-7)
            self.assertLessEqual(float(row["rms_v_m"]), float(row["max_v_m"]))
        # The RMS at these two probe locations can increase despite a smaller
        # global work error. This test would fail if the probes measured only centers.
        fixed = Key("bend", F0, 4, 1, "uniform", "center")
        self.assertGreater(
            float(probe[fixed._replace(method="galerkin")]["rms_v_m"]),
            float(probe[fixed]["rms_v_m"]),
        )
        work = list(read("work"))
        self.assertEqual(len(work), 30)
        for row in work:
            key = Key(
                row["case"],
                int(row["hz"]),
                int(row["count"]),
                int(row["parts"]),
                row["move"],
                row["method"],
            )
            result = self.rows[key]
            self.assertLess(abs(float(row["work_w"]) - float(result["accepted_w"])), 1e-12)
            self.assertLess(abs(float(row["radiated_w"]) - float(result["radiated_w"])), 1e-12)
            difference = float(row["radiated_w"]) - float(row["work_w"]) - float(row["operator_w"])
            self.assertLess(abs(difference - float(row["residual_w"])), 1e-12)
            if row["method"] == "galerkin":
                self.assertLess(abs(difference), 1e-12)

    def test_quarter_samples_can_reverse_the_integrated_comparison(self):
        probe = records("probes")
        values = {}
        for row in read("integrated"):
            key = Key(
                row["case"],
                int(row["hz"]),
                int(row["count"]),
                int(row["parts"]),
                row["move"],
                row["method"],
            )
            values[key, int(row["order"])] = float(row["rms_v_m"])
        self.assertEqual(len(values), 28)
        for key, order in values:
            if order == 20:
                self.assertAlmostEqual(values[key, 10], values[key, 20], places=7)
        for n in (24, 37):
            point = Key("dipole", F0, n, 3, "uniform", "center")
            gal = point._replace(method="galerkin")
            self.assertLess(float(probe[gal]["rms_v_m"]), float(probe[point]["rms_v_m"]))
            self.assertGreater(values[gal, 20], values[point, 20])

    def test_peaks_at_joints(self):
        tips = list(read("tips"))
        self.assertEqual(len(tips), 108)
        for row in tips:
            key = Key(
                row["case"],
                int(row["hz"]),
                int(row["count"]),
                int(row["parts"]),
                row["move"],
                row["method"],
            )
            self.assertAlmostEqual(
                float(row["peak_center_a"]), float(self.rows[key]["peak_center_a"]), places=8
            )
            self.assertAlmostEqual(float(row["feed_abs_a"]), 1 / abs(z(self.rows[key])), places=8)

        def values(method):
            return [
                r
                for r in tips
                if r["case"] == "pair" and int(r["count"]) == 128 and r["method"] == method
            ]

        a, b = values("linear"), values("tube")
        self.assertEqual(len(a), 9)
        self.assertEqual(len(b), 9)
        self.assertGreater(float(a[0]["peak_endpoint_a"]), 3.76)
        self.assertLess(float(b[0]["peak_endpoint_a"]), 0.108)
        imag = [float(r["imag_a"]) for r in a[1:5]]
        self.assertTrue(all(x * y < 0 for x, y in zip(imag, imag[1:])))

    def test_derivatives(self):
        ds = records("sensitivity")
        self.assertEqual(
            set(ds),
            {
                Key(*s.key, m)
                for s in sensitivity.measured_cases()
                for m in run.methods(s, include_rims=True)
            },
        )
        matched = {
            Key(
                "graded", int(row["hz"]), int(row["count"]), int(row["parts"]), "tips", "zero_tube"
            ): row
            for row in read("rims")
            if row["method"] == "zero_tube" and row["move"] == "tips" and row["order"] == "16"
        }
        for key, row in ds.items():
            target = matched[key] if key.method == "zero_tube" else self.rows[key]
            self.assertLess(abs(z(row) - z(target)), 1e-7)
            for order in ("coarse", "fine"):
                fd = complex(float(row[f"fd_{order}_r"]), float(row[f"fd_{order}_x"]))
                self.assertLess(change(fd, slope(row)), 1e-5, key)
        refs = {}
        for row in read("length_reference"):
            fd = (z(row, "high_") - z(row, "low_")) / (2 * float(row["step_m"]))
            self.assertAlmostEqual(abs(fd - slope(row)), 0, places=7)
            refs[int(row["hz"]), int(row["modes"]), float(row["step_m"])] = fd
        for hz in sensitivity.FREQUENCIES:
            target = refs[hz, 1024, 2.5e-5]
            self.assertLess(change(target, refs[hz, 1024, 5e-5]), 1e-6)
            self.assertLess(change(target, refs[hz, 512, 2.5e-5]), 5e-5)
            self.assertLess(change(target, slope(ds["graded", hz, 64, 6, "tips", "tube"])), 0.007)
            matched = slope(ds["graded", hz, 64, 6, "tips", "zero_tube"])
            self.assertLess(change(target, matched), 0.0011)
            self.assertLess(change(target.real, matched.real), 0.008)

        def span(m):
            return change(*(slope(ds["feeder50", 7_100_000, n, 1, "uniform", m]) for n in (1, 4)))

        self.assertLess(span("galerkin"), 0.0061)
        self.assertGreater(span("center"), 0.26)

        small = next(s for s in sensitivity.measured_cases() if s.case == "graded")
        actual = sensitivity.derivative(small, "zero_tube")
        self.assertLess(change(slope(actual), slope(ds[(*small.key, "zero_tube")])), 1e-7)
        bent = Plan(checks._fixture("bend").model)
        with self.assertRaises(ValueError):
            run.solve(bent, bent.geometry(), "zero_tube")

    def test_live_records(self):
        for sample in (meshes.dipole(), meshes.feeder(1), checks._fixture("parallel_lines")):
            for row in run._rows((sample, False)):
                saved = self.rows[Key(*sample.key, row["method"])]
                for key in (
                    "r_ohm",
                    "x_ohm",
                    "theta90_real_v",
                    "phi90_imag_v",
                    "gain45_dbi",
                    "accepted_w",
                    "radiated_w",
                ):
                    self.assertTrue(
                        math.isclose(row[key], float(saved[key]), rel_tol=1e-8, abs_tol=1e-10), key
                    )
        costs = list(read("cost"))
        self.assertEqual(len(costs), 29)
        for row in costs:
            self.assertTrue(
                0 < float(row["min_ms"]) <= float(row["median_ms"]) <= float(row["max_ms"])
            )
            self.assertEqual(int(row["repeats"]), 7)
