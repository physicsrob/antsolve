"""Bound deck expansion and Antsolve's dense arrays before allocating them."""

import unittest
from unittest.mock import patch
import warnings

import numpy as np

import antsolve
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.kernels.extension import Blocks
from antsolve.solvers import kernels, resources
from antsolve.solvers.integrals import blocked
from tests.test_cli_solvers import _invoke

WIRE = "CE\nGW 1 11 -.25 0 .2 .25 0 .2 .001\nGE\n"
DRIVE = "EX 0 1 6 0 1\nXQ\n"
DIPOLE = WIRE + DRIVE + "EN\n"
SWEEP = WIRE + "FR 0 101 0 0 250 .5\nEX 1 1 361 0 90 0 0 0 1\nXQ\nEN\n"


class ActionBudget(unittest.TestCase):
    def test_check_before_expanding_a_sweep(self):
        with (
            patch("antsolve.program.Execution", side_effect=AssertionError("expanded a sweep")),
            self.assertRaisesRegex(antsolve.Unsupported, r"line 6 \(XQ\).*36461.*max_actions=200"),
        ):
            antsolve.parse_program(SWEEP, max_actions=200)

    def test_saves_jobs_and_reused_observations_share_a_budget(self):
        # The RP observes the last of two solved frequencies. The final XQ
        # does nothing. Neither the new job nor the reused drive resets the limit.
        text = WIRE + "WG\nNX\n" + WIRE + "FR 0 2 0 0 250 .5\n" + DRIVE
        text += "RP 0 1 1 1000 0 0\nXQ\nEN\n"
        complete = antsolve.parse_program(text, max_actions=4)
        self.assertEqual([e.trigger.code for e in complete.executions], ["WG", "XQ", "XQ", "RP"])
        self.assertEqual(antsolve.parse_program(text, max_actions=None), complete)
        for method in (antsolve.DefaultSolver(), antsolve.NEC2()):
            with (
                self.subTest(method=method.name),
                self.assertRaisesRegex(antsolve.Unsupported, r"\(RP\).*4 actions.*max_actions=3"),
            ):
                method.simulate(text, max_actions=3)

    def test_aggregate_opt_out_keeps_per_request_limits(self):
        with self.assertRaisesRegex(antsolve.Unsupported, "frequency and incidence count"):
            antsolve.parse_program(SWEEP.replace("101", "301"), max_actions=None)

    def test_invalid_limits(self):
        for value in (0, -1, 1.5, True):
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, "max_actions"):
                    antsolve.parse_program(DIPOLE, max_actions=value)
                with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
                    antsolve.DefaultSolver(max_matrix_bytes=value)


class MatrixBudget(unittest.TestCase):
    def test_counts_internal_knots_before_allocating_a_basis(self):
        # Eleven entered intervals plus four extra cuts at each open end.
        size = 16 * (3 * 19) ** 2
        with (
            patch.object(kernels.Integrated, "_basis", side_effect=AssertionError("basis")),
            self.assertRaisesRegex(
                antsolve.Unsupported,
                rf"line 5 \(XQ\).*dense.*11 requested.*19 internal.*{size} bytes.*max_matrix_bytes",
            ),
        ):
            antsolve.DefaultSolver(max_matrix_bytes=size - 1).simulate(DIPOLE)

    def test_physical_design_and_subdivisions(self):
        a, b = Point(-0.01, 0, 0.2), Point(0.01, 0, 0.2)
        arms = {
            "a": wire(Point(-0.25, 0, 0.2), a, radius=0.001),
            "b": wire(b, Point(0.25, 0, 0.2), radius=0.001),
        }
        source = Voltage(a, b)
        mesh = mesh_for(arms, source, counts={"a": (5,), "b": (5,)})
        method = antsolve.DefaultSolver(max_matrix_bytes=16 * (3 * 19) ** 2)
        bound = method.solve(arms, source, frequency_hz=300e6, mesh=mesh)
        self.assertTrue(bound.impedance_ohm.isfinite())
        with self.assertRaisesRegex(ValueError, "11 requested and 30 internal"):
            method.solve(arms, source, frequency_hz=300e6, mesh=mesh, subdivisions=2)

    def test_blocked_operator_and_dense_fallback(self):
        size = 16 * 19**2
        with (
            patch.object(blocked, "_MIN_SIZE", 1),
            patch.object(blocked, "_TILE", 5),
        ):
            with self.assertRaisesRegex(antsolve.Unsupported, rf"blocked.*{size} bytes"):
                antsolve.DefaultSolver(max_matrix_bytes=size - 1).simulate(DIPOLE)
            method = antsolve.DefaultSolver(max_matrix_bytes=size)
            self.assertEqual(len(method.simulate(DIPOLE).results), 1)
            soil = DIPOLE.replace("GE\n", "GE\nGN 0 0 0 0 13 .005\n")
            with self.assertRaisesRegex(antsolve.Unsupported, r"dense.*57 x 57"):
                method.simulate(soil)

    def test_restore_charges_only_for_the_maps_rebuilt(self):
        saved = antsolve.simulate(WIRE + "WG\nEN\n").saves[0].file
        restart = "CE\nGF\nGE\n" + DRIVE + "EN\n"
        size = 16 * 3 * 19**2
        with self.assertRaisesRegex(antsolve.Unsupported, r"dense.*57 x 19"):
            antsolve.DefaultSolver(max_matrix_bytes=size - 1).simulate(restart, green=saved)
        run = antsolve.DefaultSolver(max_matrix_bytes=size).simulate(restart, green=saved)
        self.assertEqual(len(run.results), 1)

    def test_include_both_patch_unknowns(self):
        surface = "CE\nSP 0 1 -.1 -.1 .1 .1 -.1 .1\nSC 0 1 .1 .1 .1\n"
        text = surface + "GE\nEX 1 1 1 0 90 0 0 0 1\nXQ\nEN\n"
        with (
            self.assertWarns(antsolve.AccuracyWarning),
            self.assertRaisesRegex(antsolve.Unsupported, r"64 bytes.*2 x 2"),
        ):
            antsolve.DefaultSolver(max_matrix_bytes=63).simulate(text)

    def test_joining_saved_wires_can_require_a_larger_restart_matrix(self):
        # Filling seven gaps removes most of the old end knots. The new
        # wire has 23 intervals, but the restart also retires 66 old rows.
        def spans(start):
            return "".join(
                f"GW {i + 1} 1 {i / 32} 0 0 {(i + 1) / 32} 0 0 .00001\n"
                for i in range(start, 15, 2)
            )

        original = spans(0)
        extension = spans(1) + "GE\nEX 0 1 1 0 1\nXQ\nEN\n"
        saved = antsolve.simulate("CE\n" + original + "GE\nWG\nEN\n").saves[0].file
        reader = "CE\nGF\n" + extension
        size = 16 * 83**2
        with (
            patch.object(Blocks, "from_columns", side_effect=AssertionError("allocated border")),
            self.assertRaisesRegex(antsolve.Unsupported, r"restart.*110224 bytes.*83 x 83"),
        ):
            antsolve.DefaultSolver(max_matrix_bytes=size - 1).simulate(reader, green=saved)
        method = antsolve.DefaultSolver(max_matrix_bytes=size)
        result = method.simulate(reader, green=saved).results[0]
        direct = method.simulate("CE\n" + original + extension).results[0]
        np.testing.assert_allclose(result.solution.currents, direct.solution.currents, rtol=1e-10)

    def test_default_budget_warns_without_changing_the_result(self):
        with patch.object(resources, "_WARN_BYTES", 1):
            with self.assertWarnsRegex(antsolve.MatrixSizeWarning, r"dense.*19 internal"):
                ordinary = antsolve.simulate(DIPOLE)
            with warnings.catch_warnings():
                warnings.simplefilter("error", antsolve.MatrixSizeWarning)
                explicit = antsolve.DefaultSolver(max_matrix_bytes=16 * 57**2).simulate(DIPOLE)
                antsolve.compat.simulate(DIPOLE)
        self.assertEqual(ordinary.results[0].impedances, explicit.results[0].impedances)


class ResourceCLI(unittest.TestCase):
    def test_cli_reports_limits_without_rendering(self):
        cases = (
            (("--max-actions", 0), DIPOLE, 2, "positive"),
            (("--max-actions", 100), SWEEP, 3, "max_actions=100"),
            (("--max-matrix-mib", 0), DIPOLE, 2, "positive"),
            (("--compat", "--max-matrix-mib", 1), DIPOLE, 2, "requires the default solver"),
            (
                ("--max-matrix-mib", 1),
                DIPOLE.replace("1 11", "1 81"),
                3,
                "max_matrix_bytes=1048576",
            ),
        )
        for args, text, expected, message in cases:
            with self.subTest(args=args):
                status, report, error = _invoke(*args, "-", data=text.encode())
                self.assertEqual((status, report), (expected, b""))
                self.assertIn(message, error)

    def test_cli_warning_stays_on_stderr(self):
        with patch.object(resources, "_WARN_BYTES", 1):
            status, report, error = _invoke("-", data=DIPOLE.encode())
        self.assertEqual(status, 0)
        self.assertIn("antsolve: matrix size warning:", error)
        self.assertNotIn(b"matrix size warning", report)
