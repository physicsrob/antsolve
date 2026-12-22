"""Physics controls, separate from the historical NEC-2 conformance tests."""

from itertools import islice, product
from math import pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from compatibility.validation import native, score
from experiments.galerkin import compare, flux, meshes
from experiments.solvers.validation import (
    asymmetric,
    cube,
    cube_power,
    manual,
    passive,
    rectangles,
    step,
    straight,
    taper,
)
from experiments.integration.study import LineControl
from antsolve import parse_program
from antsolve.kernels import NEC2 as constants
from antsolve.kernels import Plan
from antsolve.solvers import sinusoidal
from experiments.integration.study import line_map

EVIDENCE = Path(straight.__file__).with_name("evidence")


def data(name):
    return list(compare.read(name, EVIDENCE))


class WireControls(unittest.TestCase):
    def test_spectral_errors_at_a_fixed_drive(self):
        rows = compare.records("straight", root=EVIDENCE)
        keys = {
            compare.Key(*s.key, method)
            for s in straight.samples()
            for method in ("galerkin", "nec2")
        }
        self.assertEqual(set(rows), keys)
        for row in rows.values():
            z = compare.z(row)
            ref = compare.z(row, "reference_")
            self.assertAlmostEqual(
                100 * abs(z - ref) / abs(ref), float(row["z_error_pct"]), delta=1e-8
            )
        # Check both port conventions through a live solve.
        for live in islice(straight.rows(), 2):
            expected = rows[compare.Key(*(live[k] for k in compare.Key._fields))]
            for name in ("native_i_real_a", "native_i_imag_a", "r_ohm", "x_ohm"):
                self.assertAlmostEqual(live[name], float(expected[name]), delta=1e-8)

    def test_all_layouts_preserve_the_source_and_wires(self):
        for spacing, factor in product(passive.SPACINGS, passive.FACTORS):
            original = meshes.feeder(factor, spacing=spacing).model
            for layout in passive.LAYOUTS:
                m = passive.fixture(spacing, factor, layout).model
                self.assertEqual(
                    (m.sources, m.wires[-1], m.n),
                    (original.sources, original.wires[-1], original.n),
                )
                for w in original.wires[:-1]:
                    pieces = [p for p in m.wires if p.tag == w.tag]
                    self.assertEqual((pieces[0].a, pieces[-1].b), (w.a, w.b))
                    self.assertTrue(all(p.b == q.a for p, q in zip(pieces, pieces[1:])))
                    self.assertAlmostEqual(
                        sum(np.linalg.norm(np.subtract(p.a, p.b)) for p in pieces),
                        np.linalg.norm(np.subtract(w.a, w.b)),
                    )

    def test_asymmetric_prediction_on_all_preselected_boxes(self):
        # Apply the published comparison to the frozen measurements. Keep signed
        # values so a worse result at the feed cannot disappear into the total.
        rows = data("asymmetric")
        peaks = {}
        for f, k, layout in asymmetric.cases():
            m, sample = asymmetric.doublet(f, k, layout)
            self.assertEqual((m.wires[0].b[0], m.wires[1].b[0]), (-11.5, 8.5))
            self.assertEqual((sample.model.n, sample.model.f), (24 * k + 1, f))
            self.assertEqual(m.wires[-1], sample.model.wires[-1])
            results = {}
            for r in rows:
                if (float(r["frequency_mhz"]), int(r["segments"]), r["layout"]) != (f, m.n, layout):
                    continue
                supply = float(r["accepted_uW"])
                power = float(r["exterior_uW"]) - (supply if r["end"] == "drive" else 0)
                percent = 100 * power / supply
                self.assertAlmostEqual(percent, float(r["residual_pct"]), delta=1e-8)
                key = (r["end"], (float(r["x_m"]), float(r["z_m"])), int(r["surface_order"]))
                self.assertNotIn(key, results)
                results[key] = percent
            self.assertEqual(
                set(results), set(product(("drive", "upper"), asymmetric.SITES, (16, 24)))
            )
            peaks[f, k, layout] = max(abs(v) for (_, _, order), v in results.items() if order == 24)
            for end, site in product(("drive", "upper"), asymmetric.SITES):
                self.assertAlmostEqual(results[end, site, 16], results[end, site, 24], delta=1e-6)
        for f, k, layout in peaks:
            if layout != "uniform":
                continue
            graded = peaks[f, k, "both"]
            reduction = peaks[f, k, "uniform"] - graded
            self.assertLess(graded, reduction)
            if k == 4:
                self.assertLess(abs(graded - peaks[f, 8, "both"]), reduction / 4)

    def test_line_work_has_the_right_sign_and_units(self):
        g, abc, values = passive._solve((0.05, 1, "uniform"))
        whole = passive.line_work(g, abc, True, 15, 12)
        self.assertAlmostEqual(whole.sum().item(), values["accepted_uW"], delta=1e-7)
        inside = passive.line_work(g, abc, True, 0.5, 12)
        self.assertEqual(inside[-1].item(), 0)
        # Separate surface integral of the exterior fields, excluding metal.
        model = meshes.feeder(1, spacing=0.05).model
        (exterior,) = flux.outward(g, [abc], flux.box(model, True, 0.5, 12), 14)
        self.assertAlmostEqual(exterior, inside.sum().item(), delta=0.02)

    def test_independent_box_cuts_and_apertures(self):
        rows = data("passive")
        self.assertEqual(len(rows), 2 * 4 * 4 * 2 * 2 * 7)
        for result in data("rectangles"):
            s = float(result["spacing_m"])
            x, z, work = rectangles.select(rows, s, 97, result["layout"])
            self.assertEqual((x, z), (float(result["arm_m"]), float(result["feeder_m"])))
            self.assertAlmostEqual(work, float(result["line_uW"]), delta=1e-9)
            y = sqrt(x * z)
            model = meshes.feeder(1, spacing=s).model
            _, areas = flux.box(model, True, (x, y, z), 16)
            # Both arm holes are on x faces. Both line holes are on the bottom.
            expected = 8 * np.array([y * z, x * z, x * y]) - pi * 1e-6 * np.array([2, 0, 2])
            np.testing.assert_allclose(abs(areas).sum(0), expected, rtol=0, atol=1e-9)


class ReferenceControls(unittest.TestCase):
    def test_same_manual_programs_and_observables(self):
        cases = manual.inputs()
        saved = score.read_rows(EVIDENCE / "manual.csv")
        self.assertEqual(set(cases), set(saved))
        self.assertEqual(len(saved), 235)
        controls = data("manual-controls")
        self.assertCountEqual(
            (r["case"] for r in controls),
            (t.name for t in cases if t.needs_gain or t.family == "loop"),
        )
        for family in ("loop", "feed"):
            t = next(t for t in cases if t.family == family)
            row = manual.measure(t, cases[t])
            for name, value in saved[t].items():
                np.testing.assert_allclose(row[name], value, rtol=1e-8, atol=1e-11)

    def test_interrupted_probes_only_resume_matching_unfinished_work(self):
        trials = [t for t in manual.inputs() if t.family == "feed"][:2]

        def partial(*args):
            yield {"case": trials[0].name}
            raise InterruptedError()

        with (
            TemporaryDirectory() as tmp,
            patch.object(manual, "inputs", return_value=dict.fromkeys(trials)),
        ):
            path = Path(tmp) / "run"
            with (
                patch.object(manual, "_measurements", partial),
                self.assertRaises(InterruptedError),
            ):
                manual.run(path)
            with (
                patch.object(manual, "_identity", return_value=["changed"]),
                self.assertRaisesRegex(ValueError, "changed"),
            ):
                manual.run(path, resume=True)
            second = {"case": trials[1].name}
            with (
                patch.object(manual, "_measurements", return_value=[second]) as remaining,
                patch.object(manual, "save") as save,
            ):
                manual.run(path, resume=True)
            self.assertEqual(remaining.call_args.args[:2], ({trials[1]: None}, 1))
            self.assertIsInstance(remaining.call_args.args[2], manual.LineControl)
            remaining.assert_called_once()
            save.assert_called_once_with([{"case": trials[0].name}, second], path)
            self.assertEqual(list(path.parent.iterdir()), [])

    def test_projected_transfer_admittances_from_two_deck_drives(self):
        # Independently recover both columns from equal and opposite voltages.
        # The same two physical intervals must be tested after a three-way split.
        t = next(
            t
            for t, same in taper.cases()
            if t.mesh == 1 and t.variant == "high_pec_ek" and not same
        )
        prefix = native.deck(t).decode().split("EX ")[0]
        drives = "".join(f"EX 0 5 1 0 1\nEX 0 6 1 0 {v}\nXQ\n" for v in (1, -1))
        for parts in (1, 3):
            first, second = (
                LineControl().simulate(prefix + drives + "EN\n", subdivisions=parts).results
            )
            currents = np.column_stack(
                [[p.current for p in r.solution.ports] for r in (first, second)]
            )
            measured = 500 * currents @ np.array([[1, 1], [1, -1]])
            test = next(
                c for c, s in taper.cases() if not s and c.variant == t.variant and c.mesh == parts
            )
            p = Plan(parse_program(native.deck(test)).executions[0].model, kh=None)
            g = p.geometry()
            trial = sinusoidal._trial(p, g)
            tested, _ = line_map(p, g, trial)
            row = taper.evaluate(
                p, g, trial, tested @ trial.flatten(0, 1), taper.ports(p, parts, parts)
            )
            for i, j in ((0, 1), (1, 0)):
                key = f"y{i+1}{j+1}"
                expected = complex(row[key + "_real_mS"], row[key + "_imag_mS"])
                np.testing.assert_allclose(measured[i, j], expected, rtol=1e-9, atol=1e-11)
            self.assertAlmostEqual(row["symmetric"] + row["skew"], 1, delta=1e-10)

    def test_single_step_through_the_deck_and_direct_work_integral(self):
        deck = (EVIDENCE.parent / "step.nec").read_bytes()
        for parts in (1, 3):
            (result,) = LineControl().simulate(deck, subdivisions=parts).results
            row = step.measure(14, 2, True, parts)
            expected = complex(row["r_ohm"], row["x_ohm"])
            np.testing.assert_allclose(result.impedances[0], expected, rtol=1e-10)
            (response,) = result.observations
            angle = np.deg2rad(response.points[:, 1])
            gain = 10 ** (response.pattern.total_db.flatten() / 10)
            self.assertAlmostEqual(
                np.trapezoid(gain * np.sin(angle), angle) / 2, row["radiation"], delta=1e-8
            )

    def test_step_contributions_close_both_port_and_work_differences(self):
        for parts in (1, 3):
            result = step.measure(14, 2, True, parts)
            terms = list(step.terms(14, 2, parts))

            def transfer(name):
                return complex(result[name + "_real_mS"], result[name + "_imag_mS"])

            measured = transfer("y21") - transfer("y12")
            projected = sum(complex(r["real_mS"], r["imag_mS"]) for r in terms)
            self.assertLess(abs(projected - measured), 1e-10)
            self.assertAlmostEqual(sum(r["skew_work"] for r in terms), result["skew"], delta=1e-10)

    def test_stepped_wire_work_decomposition_and_independent_projection(self):
        rows = data("taper")
        self.assertEqual(len(rows), 28)
        for row in rows:
            self.assertAlmostEqual(float(row["symmetric"]) + float(row["skew"]), 1, delta=1e-10)
            if row["rule"] == "field":
                self.assertLess(float(row["matrix_change"]), 1e-9)
            if "thin" in row["case"] or row["radii"] == "uniform":
                self.assertLess(float(row["exchange_pct"]), 1e-9)
        # The same models went through the public simulator using an angular cut.
        public = {r["case"]: r for r in data("manual")}
        for name in {r["case"] for r in rows}:
            narrow = min(
                (r for r in rows if r["case"] == name and r["radii"] == "stepped"),
                key=lambda r: float(r["drive_m"]),
            )
            self.assertAlmostEqual(
                float(narrow["radiation"]), float(public[name]["power_05deg"]), delta=1e-8
            )

    def test_hemisphere_from_two_complex_polarizations(self):
        points = np.array(list(product(np.arange(0, 360, 2.5), np.arange(0, 91, 1.25))))[:, ::-1]
        # Unit power per steradian in total, shared by two polarizations.
        values = np.tile(np.array([1j, 1]) * sqrt(constants.eta), (len(points), 1))
        obs = SimpleNamespace(points=points, values=values)
        self.assertAlmostEqual(cube_power.hemisphere(obs, 1), 2 * pi, delta=1e-8)
        self.assertEqual(len(data("cube-power")), 2 * len(list(cube_power.cases())))

    def test_cube_location_normals_area_and_drive(self):
        for position, top, n in product(("center", "corner"), (11, 21), (8, 16)):
            program = parse_program(cube.deck(position, 1140, top, n))
            m = program.executions[0].model
            (wire,) = m.wires
            self.assertEqual(m.ground, 1)
            self.assertAlmostEqual(
                np.linalg.norm(wire.a[:2]), 0 if position == "center" else 0.0515, delta=1e-9
            )
            self.assertAlmostEqual(sum(p.area for p in m.patches), 0.05, delta=1e-10)
            direction = np.cross([p.t1 for p in m.patches], [p.t2 for p in m.patches])
            displacements = np.array([p.center for p in m.patches]) - [0, 0, 0.05]
            np.testing.assert_allclose(
                (direction * displacements).sum(1) * [p.sign for p in m.patches], 0.05
            )
            self.assertAlmostEqual(len(m.sources) * 0.06 / n, 0.0075)
            self.assertEqual(sum(v for _, _, v in m.sources), 1)
            pattern = parse_program(cube.deck(position, 1140, top, n, pattern=True))
            self.assertEqual(m, pattern.executions[0].model)

    def test_cube_observations_preserve_port_and_measurement(self):
        targets = {(p, f): y for p, f, y in cube.measurements()}
        rows = data("cube")
        self.assertEqual(len(rows), 16 * 2 * 2 * 3)

        def key(row):
            return tuple(row[k] for k in ("position", "frequency_mhz", "solver", "top", "segments"))

        fixed = {}
        for row in rows:
            y = 1000 / complex(float(row["R_ohm"]), float(row["X_ohm"]))
            expected = targets[row["position"], int(row["frequency_mhz"])]
            recorded = complex(float(row["G_error_mS"]), float(row["B_error_mS"]))
            self.assertLess(abs(y - expected - recorded), 1e-8)
            if float(row["drive_mm"]) == 7.5:
                fixed[key(row)] = y
        self.assertEqual(len(fixed), 128)
        for row in data("cube-power"):
            if row["position"] != "bare":
                y = complex(float(row["G_mS"]), float(row["B_mS"]))
                self.assertLess(abs(y - fixed[key(row)]), 1e-8)
            self.assertAlmostEqual(float(row["G_mS"]), 2000 * float(row["accepted_w"]), delta=1e-8)
            self.assertLess(abs(float(row["ratio_36"]) - float(row["ratio_72"])), 2e-6)
