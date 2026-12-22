"""The decision criteria declared in experiments/solvers/default/protocol.md."""

import csv
from math import hypot
import unittest

import numpy as np

from compatibility.validation import native, score
from experiments.solvers.default import band, earth, feeder, scattering, steps, straight
from experiments.solvers.validation import taper
import antsolve


def rows(name):
    with (band.ROOT / f"{name}.csv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def indexed(name, *columns):
    data = rows(name)
    result = {tuple(row[k] for k in columns): row for row in data}
    if len(result) != len(data):
        raise AssertionError(f"duplicate cases in {name}")
    return result


def compare_row(test, actual, expected, *, atol=1e-9):
    test.assertEqual(actual.keys(), expected.keys())
    for name, value in actual.items():
        if isinstance(value, str):
            test.assertEqual(value, expected[name], name)
        else:
            np.testing.assert_allclose(
                value, float(expected[name]), rtol=3e-8, atol=atol, err_msg=name
            )


class DefaultSolverEvidence(unittest.TestCase):
    def test_optical_theorem(self):
        recorded = indexed("scattering", "body", "kind", "solver", "cuts")
        self.assertEqual(len(recorded), 36)
        for row in scattering.cases():
            key = tuple(str(row[k]) for k in ("body", "kind", "solver", "cuts"))
            with self.subTest(case=key):
                compare_row(self, row, recorded.pop(key), atol=3e-10)
                self.assertGreater(row["extinction_w"], 0)
                self.assertGreater(row["scattered_w"], 0)
                if row["body"] == "tilted":
                    self.assertEqual(row["loss_w"], 0)
                else:
                    self.assertGreater(row["loss_w"], 0)
                self.assertLess(abs(row["refinement"]), 1e-6)
                if row["solver"] == "default":
                    self.assertLess(abs(row["imbalance"]), 1e-3)
        self.assertFalse(recorded)

    def test_independent_spectral_predictions(self):
        ref = indexed("spectrum", "mhz", "gap_mm", "modes")
        observed = indexed("band", "mhz", "gap_mm", "solver", "arm")
        cases = {(250, 0), (320, 0), (450, 0), (560, 0), (270, 8), (270, 16), (315, 8), (315, 16)}
        self.assertEqual(len(ref), 2 * len(cases))
        self.assertEqual(len(observed), 6 * len(cases))
        for f, g in sorted(cases):
            with self.subTest(mhz=f, gap_mm=g):
                key = str(f), str(g)
                target = ref[key + ("1024",)]
                change = band.errors(ref[key + ("512",)], target)
                self.assertLess(change["z_pct"], 0.002)
                self.assertLess(change["field_pct"], 1e-6)
                self.assertLess(change["power_pct"], 1e-6)
                for n, p in band.CUTS:
                    for method in ("default", "nec2"):
                        row = observed[key + (method, str(n))]
                        self.assertEqual(int(row["drive"]), p)
                        for metric, value in band.errors(row, target).items():
                            self.assertAlmostEqual(value, float(row[metric]), delta=1e-8)
                historical = band.errors(observed[key + ("nec2", "48")], target)
                current = observed[key + ("default", "48")]
                error = band.errors(current, target)
                movement = band.errors(current, observed[key + ("default", "96")])
                for name, budget in (("z_pct", 1.0), ("field_pct", 1.0), ("power_pct", 2.0)):
                    self.assertLess(error[name], budget)
                    self.assertLess(movement[name], budget / 2)
                    if historical[name] > budget:
                        self.assertLess(error[name], historical[name] / 2)
                        self.assertLess(movement[name], (historical[name] - error[name]) / 4)

    def test_horizontal_dipole_over_a_half_space(self):
        reference = indexed("earth-reference", "height_mm", "ground", "refined", "modes")
        result = indexed("earth", "height_mm", "gn", "arm", "solver")
        before = indexed("earth-before", "height_mm", "gn", "arm", "solver")
        self.assertEqual(len(reference), 24)
        self.assertEqual(len(result), 54)
        self.assertEqual(result.keys(), before.keys())
        for key, row in result.items():
            if key[1] != "2" or key[3] != "default":
                self.assertEqual(row, before[key])
        for h in ("100", "250", "500"):
            for medium, gn in (("pec", "1"), ("soil", "2")):
                target = reference[h, medium, "1", "1024"]
                for refined in ("0", "1"):
                    for count in ("512", "1024"):
                        row = reference[h, medium, refined, count]
                        if medium == "pec":
                            self.assertLess(float(row["image_error"]), 1e-4)
                        self.assertLess(abs(float(row["imbalance"])), 1e-4)
                        self.assertLess(max(earth.errors(row, target)), 5e-4)
                mid = result[h, gn, "24", "default"]
                high = result[h, gn, "48", "default"]
                for error, change, budget in zip(
                    earth.errors(mid, target),
                    earth.errors(mid, high),
                    (0.01, 0.01, 0.02),
                    strict=True,
                ):
                    self.assertLess(error, budget)
                    self.assertLess(change, budget / 2)
        # This height exposed the Norton discrepancy. Keep a live solve in the suite.
        for row in earth.measure((500, 2, (24, 6))):
            compare_row(self, row, result["500", "2", "24", row["solver"]])
        target = reference["500", "soil", "1", "1024"]
        self.assertGreater(earth.errors(before["500", "2", "24", "default"], target)[0], 0.01)

    def test_additional_soils_and_heights(self):
        ref = indexed("earth-additional-reference", "height_mm", "ground", "refined", "modes")
        result = indexed("earth-additional", "height_mm", "ground", "arm", "solver")
        self.assertEqual(len(ref), 32)
        self.assertEqual(len(result), 48)
        for mm, medium in earth.ADDITIONAL:
            key = str(mm), medium
            with self.subTest(height_mm=mm, ground=medium):
                target = ref[key + ("1", "1024")]
                for a in ("0", "1"):
                    for n in ("512", "1024"):
                        r = ref[key + (a, n)]
                        self.assertLess(abs(float(r["imbalance"])), 1e-4)
                        self.assertLess(max(earth.errors(r, target)), 5e-4)
                for arm, driven in earth.CUTS:
                    for solver in ("default", "nec2"):
                        r = result[key + (str(arm), solver)]
                        self.assertEqual((r["gn"], int(r["drive"])), ("2", driven))
                mid = result[key + ("24", "default")]
                fine = result[key + ("48", "default")]
                for error, change, budget in zip(
                    earth.errors(mid, target),
                    earth.errors(mid, fine),
                    (0.01, 0.01, 0.02),
                    strict=True,
                ):
                    self.assertLess(error, budget)
                    self.assertLess(change, budget / 2)

    def test_recompute_one_single_and_one_pair(self):
        saved = indexed("band", "mhz", "gap_mm", "solver", "arm")
        for case in band.cases():
            ref, n, p = case
            key = ref["mhz"], ref["gap_mm"]
            if n == 48 and key in (("560", "0"), ("315", "8")):
                for row in band.measure(case):
                    compare_row(self, row, saved[key + (row["solver"], "48")])

    def test_original_cylinders(self):
        data = indexed("straight", "gap_mm", "arm", "solver")
        self.assertEqual(len(data), 24)
        for case in straight.cases():
            gap, n, p, ref = case
            for method in ("default", "nec2"):
                r = data[str(gap), str(n), method]
                self.assertEqual(int(r["drive"]), p)
                for key, error in band.errors(r, ref).items():
                    self.assertAlmostEqual(error, float(r[key]), delta=1e-8)
                    if method == "default":
                        self.assertLess(error, 0.2 if n < 40 else 0.04)
            if n == 40:
                for run in straight.measure(case):
                    compare_row(self, run, data[str(gap), str(n), run["solver"]])

    def test_stepped_wires_reciprocity_and_work(self):
        values = indexed("steps", "case", "radii", "kernel", "segments", "drive_m")
        self.assertEqual(len(values), 54)
        for row in values.values():
            self.assertGreater(float(row["accepted_w"]), 0)
            self.assertLess(abs(1 - float(row["radiation"])), 0.001)
            self.assertLess(float(row["angular_change"]), 0.0001)
            y, z = (
                complex(float(row[k + "_real_mS"]), float(row[k + "_imag_mS"]))
                for k in ("y12", "y21")
            )
            self.assertLess(abs(2 * (y - z) / (y + z)), 1e-9)
            self.assertLess(float(row["exchange_pct"]), 1e-7)
        sample = next(case for case in steps.cases() if case == ("step", (14, 2, True, 3)))
        (live,) = steps.measure(sample)
        row = next(
            r
            for r in values.values()
            if r["case"] == live["case"] and r["segments"] == "63" and r["kernel"] == "ek"
        )
        compare_row(self, live, row)

    def test_w4rnl_exchange_through_public_deck(self):
        t = next(
            t
            for t, control in taper.cases()
            if t.mesh == 1 and t.variant == "high_pec_ek" and not control
        )
        prefix = native.deck(t).decode().split("EX ")[0]
        drives = "".join(f"EX 0 5 1 0 1\nEX 0 6 1 0 {v}\nXQ\n" for v in (1, -1))
        for n in (1, 3):
            plus, minus = antsolve.simulate(prefix + drives + "EN\n", subdivisions=n).results
            i = np.column_stack([[p.current for p in r.solution.ports] for r in (plus, minus)])
            y = 500 * i @ np.array([[1, 1], [1, -1]])
            np.testing.assert_allclose(y[0, 1], y[1, 0], rtol=1e-9)
            match = next(
                s
                for s, control in taper.cases()
                if not control and s.mesh == n and s.variant == t.variant
            )
            full = max(
                (
                    row
                    for row in rows("steps")
                    if row["case"] == match.name and row["radii"] == "stepped"
                ),
                key=lambda r: float(r["drive_m"]),
            )
            for a, b in ((0, 1), (1, 0)):
                key = f"y{a+1}{b+1}"
                expected = complex(float(full[key + "_real_mS"]), float(full[key + "_imag_mS"]))
                np.testing.assert_allclose(y[a, b], expected, rtol=1e-9)

    def test_fixed_exterior_boxes(self):
        points = indexed("feeder", "case", "mhz", "segments", "end", "x_m", "z_m", "surface_order")
        self.assertEqual(len(points), 208)
        for k, r in points.items():
            fine = points[k[:-1] + ("24",)]
            pin = float(r["accepted_uW"])
            power = float(r["outward_uW"])
            error = 100 * (power / pin - (r["end"] == "drive"))
            self.assertGreater(pin, 0)
            self.assertAlmostEqual(error, float(r["residual_pct"]), delta=2e-8)
            self.assertLess(abs(error), 0.5)
            self.assertLess(abs(error - float(fine["residual_pct"])), 1e-4)
            self.assertLess(abs(float(r["global_pct"])), 0.001)
        self.assertEqual(len(list(feeder.layouts())), 16)

    def test_fortran_protocol_and_translations(self):
        probes = score.read_rows(band.ROOT / "manual.csv")
        self.assertEqual(len(probes), 235)
        results = score.score(probes)
        control = indexed("manual-controls", "case")
        for t, r in probes.items():
            if t.family == "loop":
                translated = control[t.name,]
                self.assertGreater(float(translated["moved_R_ohm"]), 0)
                self.assertLess(abs(float(translated["moved_X_ohm"]) / r["X_ohm"] - 1), 0.003)
        for r in results["loop"]:
            self.assertFalse(r["R_negative"] or r["X_noninductive"])
            if r["error_rel"] is not None:
                self.assertLess(abs(r["error_rel"]), 0.005)
        for r in results["taper"] + results["feed"]:
            self.assertLess(r["imbalance_abs"], 0.001)
        # The close TEM line remains outside the axial-current model.
        lines = [r for r in results["line"] if r["mesh"] == 401]
        self.assertEqual(len(lines), 8)
        for r in lines:
            if r["spacing_diameters"] >= 5:
                self.assertLess(abs(r["error_rel"]), 0.01)

    def test_patch_measurements_keep_the_same_drive(self):
        joins = indexed("box", "position", "frequency_mhz", "top", "segments", "drive_mm")
        self.assertEqual(len(joins), 96)
        for key, r in joins.items():
            position, mhz, top, n, width = key
            if width != "7.5":
                continue
            self.assertLess(
                hypot(float(r["G_error_mS"]), float(r["B_error_mS"])),
                12 if position == "center" else 4,
            )
            if n == "8":
                refined = joins[position, mhz, top, "16", width]
                self.assertLess(
                    abs(
                        complex(float(r["G_mS"]), float(r["B_mS"]))
                        - complex(float(refined["G_mS"]), float(refined["B_mS"]))
                    ),
                    1.0,
                )
        power = rows("box-power")
        self.assertEqual(len(power), 18)
        for r in power:
            self.assertLess(abs(float(r["ratio_72"]) - 1), 0.05)
