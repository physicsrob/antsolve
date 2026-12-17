"""Tripwires for archived experimental claims. Timing is intentionally non-gating."""

import csv
import unittest

import numpy as np

from experiments.reference.models import RESULTS, corpus


def rows(name):
    with open(RESULTS / (name + ".csv")) as f:
        return list(csv.DictReader(f))


def peak(data, key):
    return np.max([float(r[key]) for r in data if r[key] != ""])


class Evidence(unittest.TestCase):
    def test_post_development_sample(self):
        from experiments.reference.challenge import FAMILIES, LIMITS, sample
        from experiments.reference.deck import parse
        from experiments.tensor.wire import links

        data = rows("challenge")
        self.assertEqual(len(data), 192)
        self.assertEqual(len(FAMILIES), 12)
        for (family, name, job), row in zip(sample(), data, strict=True):
            self.assertEqual(row["name"], name)
            self.assertEqual(row["family"], family)
            self.assertEqual(row["passed"], "True")
            for key, tolerance in LIMITS.items():
                self.assertLess(float(row[key]), tolerance)
            clone = parse(job.deck(name, "fixed"), "fixed")
            for a, b in zip(links(job), links(clone), strict=True):
                np.testing.assert_array_equal(a, b)

    def test_probe_does_not_change_outputs(self):
        plain, probed = rows("plain"), rows("reference")
        self.assertEqual(len(plain), 64)
        for a, b in zip(plain, probed, strict=True):
            self.assertEqual(a["name"], b["name"])
            for k in ["R", "X", "power_W", "peak_dBi", "sky_fraction"]:
                self.assertAlmostEqual(float(a[k]), float(b[k]), places=9)

    def test_parity(self):
        data = rows("parity") + rows("large")
        expected = {name for name, m in corpus() if m.ground != 2}
        for device in ["numpy", "torch"]:
            legacy = [r for r in data if r["order"] == "legacy" and r["backend"] == device]
            self.assertEqual(set(r["name"] for r in legacy), expected)
            self.assertEqual(len(legacy), 59)
            for k, limit in [
                ("current_rel", 1e-5),
                ("matrix_max_rel", 1e-6),
                ("port_rel", 1e-4),
                ("gain_max_db", 0.01),
                ("field_rel", 1e-7),
                ("power_rel", 1e-7),
            ]:
                self.assertLess(peak(legacy, k), limit)
        self.assertGreater(peak([r for r in data if r["order"] == "moment"], "current_rel"), 1e-5)

    def test_source_values(self):
        self.assertEqual(len(rows("manual")), 12)
        self.assertLess(peak(rows("manual"), "relative"), 4e-4)
        self.assertLess(peak(rows("manual"), "rescaled_relative"), 3e-5)
        self.assertEqual(len(rows("scattering")), 2)
        for r in rows("scattering"):
            self.assertLess(abs(float(r["delta_db"])), 0.005)
        self.assertEqual(len(rows("cebik")), 20)
        self.assertLess(peak(rows("cebik"), "delta_ohm"), 0.05)
        self.assertLess(peak(rows("cebik"), "tensor_rel"), 1e-8)

    def test_physics_and_failures(self):
        a = {r["check"]: float(r["relative"]) for r in rows("invariants")}
        for key, v in a.items():
            self.assertLess(v, 1e-2 if key.startswith("short_") else 1e-7)
        self.assertEqual(len(rows("heights")), 81)
        self.assertTrue(any(float(r["R"]) < 0 and r["gn"] == "0" for r in rows("heights")))
        self.assertLess(peak(rows("heights"), "tensor_port_rel"), 1e-7)
        fan = [float(r["sky_fraction"]) for r in rows("angular") if r["name"] == "fan_5"]
        self.assertGreater(min(fan), 1.5)
        measurements = {(r["name"], r["n"]): r for r in rows("mesh")}
        for n in ["11", "21", "41", "81", "161"]:
            for model, metric, sign in [("yagi", "realized_x_db", 1), ("dipole", "mismatch", -1)]:
                improvement = float(measurements[model + "_final", n][metric]) - float(
                    measurements[model + "_initial", n][metric]
                )
                self.assertGreater(sign * improvement, 0)

    def test_reuse(self):
        data = rows("reuse")
        self.assertEqual(len(data), 160)
        self.assertLess(peak(data, "impedance_rel"), 1e-8)
        self.assertLess(peak(data, "currents_rel"), 1e-8)
        self.assertLess(peak(data, "gain_error_db"), 1e-6)
        self.assertLess(peak(rows("updates"), "max_current_rel"), 1e-8)
        self.assertLess(
            peak([r for r in rows("batch") if r["order"] == "legacy"], "max_relative"), 1e-8
        )

    def test_gradients(self):
        grad = rows("gradients")
        self.assertEqual(len(grad), 87)
        self.assertLess(peak(grad, "fd5_rel"), 1e-4)
        self.assertLess(peak(grad, "adj_rel"), 1e-9)
        for r in rows("boundaries"):
            if float(r["h"]) != 1e-8:
                continue
            if r["kh"] == "disabled":
                self.assertLess(float(r["relative"]), 1e-4)
            else:
                self.assertGreater(float(r["relative"]), 10)
        for n in ("51", "255", "511"):
            a = [r for r in rows("memory") if r["n"] == n]
            np.testing.assert_allclose(
                [float(r["gradient"]) for r in a], float(a[0]["gradient"]), rtol=1e-6
            )

    def test_cross_engine_and_band(self):
        reference = rows("reference_gradients")
        self.assertEqual(len(reference), 29)
        self.assertLess(peak(reference, "relative_5"), 1e-5)
        self.assertEqual(len(rows("robustness")), 1428)
        band = rows("band")
        self.assertEqual(len(band), 404)
        for example in ("dipole", "yagi"):
            for mesh in ("21", "81"):
                a = [r for r in band if r["n"] == mesh and r["example"] == example]
                self.assertEqual(len(a), 101)
                self.assertEqual(sum(r["training"] == "True" for r in a), 11)
                if mesh == "21":
                    self.assertLess(peak(a, "objective_delta"), 1e-4)
                if example == "dipole":
                    self.assertLess(peak(a, "mismatch"), 0.4)
                else:
                    self.assertGreater(min(float(r["realized_dbi"]) for r in a), 5.0)

    def test_io(self):
        a = rows("roundtrip")
        self.assertEqual(len(a), 128)
        self.assertLessEqual(peak(a, "max_width"), 80)
        self.assertLess(peak(a, "impedance_rel"), 1e-6)
        self.assertLess(peak(a, "output_row_rel"), 1e-5)
        a = rows("frequency_order")

        def labels(seq):
            return [float(r["frequency_mhz"]) for r in a if r["sequence"] == seq]

        self.assertEqual(labels("FR XQ RP"), [300] * 3)
        self.assertEqual(labels("FR RP"), [200, 250, 300])
        self.assertEqual(labels("FR XQ FR RP"), labels("FR RP"))

    def test_stability(self):
        a = rows("precision")
        self.assertEqual(len(a), 256)
        self.assertLess(peak([r for r in a if r["corrections"] == "2"], "port_rel"), 1e-8)
        b = rows("integrals")
        self.assertEqual(len(b), 2560)
        self.assertTrue(all(r["relative"] for r in b))
        self.assertLess(
            peak([r for r in b if r["method"] == "moment" and r["order"] == "6"], "relative"), 1e-9
        )

    def test_native_and_iterative(self):
        self.assertEqual(len(rows("native_parity")), 36)
        self.assertLess(peak(rows("native_parity"), "current_rel"), 1e-8)
        self.assertLess(peak(rows("native_legacy"), "current_rel"), 1e-8)
        for r in rows("gmres"):
            if r["block"] != "0":
                self.assertEqual(int(r["info"]), 0)
                self.assertLess(float(r["actual_residual"]), 1e-8)
        cutoff = [r for r in rows("cutoff") if r["closest_m"] == "0.75" and r["method"] == "pynec"]
        for family in ("reflector_free", "reflector_soil"):
            ranks = {r["kh"]: int(r["rank6"]) for r in cutoff if r["name"] == family}
            self.assertLess(ranks["999.0"], ranks["1.0"])
