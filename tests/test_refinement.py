"""A refinement comparison is specific to the supplied measurements and setup."""

from unittest import TestCase

import numpy as np
import torch

from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement


def row(level, value, setup="dipole, fixed gap, 1 V, 7.1 MHz"):
    return RefinementSample(level, setup=setup, values={"Z": value})


def check(values, **limits):
    return check_refinement(
        (row(level, z) for level, z in enumerate(values)), tolerances={"Z": Tolerance(**limits)}
    )


class RefinementTests(TestCase):
    def test_complex_phase_and_real_power_checked_separately(self):
        samples = (
            RefinementSample(n, setup="feed A", values={"field_V": z, "heat_W": p})
            for n, z, p in ((2, 3 + 4j, 10), (4, 3 - 4j, 8), (8, 3 - 4j, 9))
        )
        report = check_refinement(
            samples,
            tolerances={"heat_W": Tolerance(relative=0.2), "field_V": Tolerance(relative=0.01)},
        )
        self.assertFalse(report.met)
        self.assertEqual(report.unresolved, ("field_V",))
        first, last = report.changes["field_V"]
        self.assertEqual((first.before, first.after), (2, 4))
        self.assertEqual((first.delta, first.absolute, first.relative), (-8j, 8, 1.6))
        self.assertIsNone(first.sign_change)
        self.assertTrue(last.met)
        self.assertEqual([step.delta for step in report.changes["heat_W"]], [-2, 1])
        self.assertEqual([step.relative for step in report.changes["heat_W"]], [0.2, 1 / 9])

    def test_two_final_quiet_steps_and_later_reversal(self):
        prefix = [2.0, 2.01, 2.02]
        self.assertFalse(check(prefix[:1], absolute=0.02).met)
        self.assertFalse(check(prefix[:2], absolute=0.02).met)
        self.assertTrue(check(prefix, absolute=0.02).met)
        history = prefix + [1.0, 1.0]
        later = check(history, absolute=0.02)
        self.assertFalse(later.met)
        self.assertEqual([step.met for step in later.changes["Z"]], [True, True, False, True])
        self.assertTrue(check(history + [1.0], absolute=0.02).met)

    def test_near_null_preserves_sign_and_uses_absolute_floor(self):
        values = [3e-13, -4e-13, 0.0]
        self.assertFalse(check(values, relative=0.01).met)
        report = check(values, relative=0.01, absolute=1e-12)
        first, second = report.changes["Z"]
        self.assertTrue(first.sign_change)
        self.assertFalse(second.sign_change)
        self.assertGreater(first.relative, 1.0)
        self.assertTrue(report.met)
        exact = check([0.0, 0j, 0j])
        self.assertTrue(exact.met)
        self.assertEqual(exact.changes["Z"][1].relative, 0.0)
        # Two insufficient tolerances do not add up to a pass.
        self.assertFalse(check([10, 9, 9], absolute=0.6, relative=0.06).met)

    def test_sign_of_slope_survives_a_large_first_change(self):
        # Imaginary material slope in nVA at 71 kHz, orders 8, 12, 16.
        # Rounded from experiments/field/low/results.json.
        report = check([28.38, -213.53, -212.30], absolute=0.5, relative=0.01)
        first, second = report.changes["Z"]
        self.assertTrue(first.sign_change)
        self.assertFalse(first.met)
        self.assertTrue(second.met)
        self.assertFalse(report.met)

    def test_nonfinite_history_does_not_disappear_under_a_quiet_tail(self):
        for bad in (float("nan"), float("inf"), complex(2, -np.inf), complex(np.nan, 1)):
            with self.subTest(bad=bad):
                report = check([1, bad, 2, 2, 2], relative=0.01)
                self.assertEqual(report.unresolved, ("Z",))
                self.assertEqual(
                    [step.met for step in report.changes["Z"]], [False, False, True, True]
                )
                self.assertIsNone(report.changes["Z"][0].relative)
                self.assertIsNone(report.changes["Z"][1].delta)
        self.assertFalse(check([1.7e308, -1.7e308, 1.7e308], relative=3).met)
        self.assertFalse(check([complex(1.7e308, 1.7e308)] * 3).met)
        # Even a relative change that rounds to zero must fail exact equality.
        self.assertFalse(check([1e300, complex(1e300, 1e-100), 1e300]).met)

    def test_snapshots_live_and_mutable_readings(self):
        z = torch.tensor(2 + 3j, requires_grad=True)
        watts = np.array(10.0)
        readings = {"Z": z, "P": watts}
        sample = RefinementSample(np.int32(1), setup="fixed feed", values=readings)
        readings.clear()
        watts[...] = 0
        with torch.no_grad():
            z.zero_()
        self.assertEqual(sample.values, {"Z": 2 + 3j, "P": 10.0})
        self.assertIsInstance(sample.values["Z"], complex)
        limits = {"P": Tolerance(), "Z": Tolerance()}
        report = check_refinement([sample], tolerances=limits)
        limits.clear()
        self.assertEqual(set(report.tolerances), {"P", "Z"})
        for mapping in (sample.values, report.changes, report.tolerances):
            with self.assertRaises(TypeError):
                mapping["Z"] = None

    def test_requires_matching_setup_names_and_increasing_levels(self):
        def compare(*samples):
            return check_refinement(samples, tolerances={"Z": Tolerance()})

        for sequence in (
            (),
            (row(1, 3), row(1, 3)),
            (row(1, 3), row(0, 3)),
            (row(1, 3), row(2, 3, setup="2 V")),
            (row(1, 3), 3.0),
            (RefinementSample(1, setup="A", values={"X": 3}),),
            (RefinementSample(1, setup="A", values={"Z": 3, "X": 3}),),
        ):
            with self.subTest(sequence=sequence), self.assertRaises(ValueError):
                compare(*sequence)
        for level in (-1, 1.0, True, np.bool_(True), "2"):
            with self.subTest(level=level), self.assertRaises(ValueError):
                row(level, 1)
        for setup in (None, 1, "", "   "):
            with self.subTest(setup=setup), self.assertRaises(ValueError):
                row(1, 1, setup)

    def test_invalid_values_and_limits(self):
        for limits in (None, {}, {"Z": 0.2}):
            with self.subTest(limits=limits), self.assertRaises(ValueError):
                check_refinement([row(1, 1)], tolerances=limits)
        for bad in (-0.1, np.inf, np.nan, True, 1j, "0.2", torch.tensor([2.0])):
            with self.subTest(limit=bad):
                with self.assertRaises(ValueError):
                    Tolerance(absolute=bad)
                with self.assertRaises(ValueError):
                    Tolerance(relative=bad)
        for bad in (
            False,
            "2",
            [1],
            2**2048,
            torch.tensor(True),
            torch.zeros(1),
            np.ones(1),
            np.ma.masked,
        ):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                row(1, bad)
        for values in (None, {}, {"": 1}, {1: 2}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                RefinementSample(1, setup="A", values=values)

    def test_fixed_feed_wire_readings_agree_with_design_diagnostics(self):
        from antsolve.design import Point, Voltage, mesh_for, solve, wire
        from antsolve.design.diagnostics import mesh_change

        a, b = Point(0, 0, -0.015), Point(0, 0, 0.015)
        wires = {
            "lower": wire(Point(0, 0, -5), a, radius=0.0015),
            "upper": wire(b, Point(0, 0, 5), radius=0.0015),
        }
        drive = Voltage(a, b)
        seed = mesh_for(wires, drive, max_length_m=1.5)
        samples, solutions = [], []
        for level in (1, 2, 3):
            mesh = seed.subdivide(wire_factor=level)
            s = solve(wires, drive, mesh=mesh, frequency_hz=14.2e6)
            solutions.append(s)
            samples.append(
                RefinementSample(
                    level,
                    setup="10 m dipole, 1 V across 30 mm, 14.2 MHz, free space",
                    values={"Z": s.impedance_ohm, "W": s.accepted_power_w},
                )
            )
        report = check_refinement(
            samples, tolerances={"Z": Tolerance(relative=0.01), "W": Tolerance(absolute=1e-4)}
        )
        for i, (before, after) in enumerate(zip(solutions, solutions[1:])):
            direct = mesh_change(before, after, azimuth_deg=0, elevation_deg=0)
            self.assertEqual(direct.drive_parts, (1, 1))
            self.assertEqual(report.changes["Z"][i].delta, direct.delta_impedance_ohm.item())
            self.assertEqual(report.changes["W"][i].delta, direct.delta_accepted_power_w.item())
