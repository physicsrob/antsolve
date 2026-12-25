"""The same program scheduler must drive each numerical implementation."""

import unittest
import weakref
from unittest.mock import patch

import numpy as np

import antsolve
from tests.reference.execution import _SharedNEC2, _untimed
from antsolve import NEC2, Galerkin, backend
from antsolve.kernels.extension import Dense

WIRE = "CE Schedule\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\nFR 0 1 0 0 299.8\n"
FEED = "EX 0 1 4 0 1\nXQ\n"
NEAR = "NE 0 2 1 1 .004 .002 .04 .1 0 0\n"
PATTERN = "RP 0 3 2 0 10. 20. 15. 30.\n"


def _report_rows(run, layout):
    return _untimed(run.render(layout=layout))


class Schedule(unittest.TestCase):
    def test_discarded_save_lives_only_until_the_last_reader(self):
        reader = "CE Reader\nGF\nGE\n" + FEED + "NX\n"
        unrelated = WIRE + FEED + "NX\n"
        for solver, k in ((NEC2(), 1), (NEC2(), 2), (Galerkin(), 2)):
            for resume in (False, True):
                with self.subTest(solver=type(solver).__name__, k=k, resume=resume):
                    data = WIRE + "WG\nNX\n" + unrelated
                    if resume:
                        data += reader + unrelated + reader
                    stream = solver.execute(
                        antsolve.parse_program(data + WIRE + FEED + "EN\n"), subdivisions=k
                    )
                    saved = weakref.ref(next(stream).file)
                    first = next(stream)
                    if resume:
                        self.assertIsNotNone(saved())
                        for _ in range(3):
                            self.assertIsNotNone(saved())
                            np.testing.assert_allclose(next(stream).impedances, first.impedances)
                    else:
                        self.assertIsNone(saved())
                    last = next(stream)
                    self.assertIsNone(saved())
                    np.testing.assert_allclose(last.impedances, first.impedances)
                    self.assertIsNone(next(stream, None))

    def test_stream_reuses_then_drops_factors_between_frequencies(self):
        program = antsolve.parse_program(
            WIRE + FEED + NEAR + "EX 0 1 2 0 .5 -.25\nXQ\nFR 0 2 0 0 301 5\n" + PATTERN + "EN\n"
        )
        factor = Dense.factor
        for solver in (antsolve, _SharedNEC2(), Galerkin()):
            factors = []

            def track(matrix):
                if factors:
                    self.assertIsNone(factors[-1](), "still holding the previous LU")
                result = factor(matrix)
                factors.append(weakref.ref(result.lu))
                return result

            with (
                self.subTest(solver=solver),
                patch.object(backend, "_schedule", wraps=backend._schedule) as schedule,
                patch.object(Dense, "factor", staticmethod(track)),
            ):
                stream = solver.execute(program)
                first = next(stream)
                schedule.assert_called_once()
                self.assertEqual(len(factors), 1)
                near = next(stream)
                self.assertIs(first.solution, near.solution)
                self.assertEqual(near.observations[0].grid.kind, "NE")
                changed = next(stream)
                self.assertIsNot(first.solution, changed.solution)
                self.assertEqual(changed.solution.ports[0].segment, 2)
                self.assertEqual(len(factors), 1)
                self.assertIsNotNone(factors[0]())
                sweep = tuple(stream)
                self.assertEqual([r.frequency_mhz for r in sweep], [301, 306])
                self.assertEqual(len(factors), 3)
                self.assertIsNone(factors[-1]())

    def test_shared_collocation_checks_actual_fields_listing_and_plot_without_delegation(self):
        data = WIRE + "EX 0 1 4 0 1\nPL 1 1 0 0\n" + PATTERN + "EN\n"
        expected = antsolve.compat.simulate(data)
        solver = _SharedNEC2()
        with (
            patch.object(backend, "prepare", side_effect=AssertionError("historical bypass")),
            patch.object(backend, "_solve", side_effect=AssertionError("historical bypass")),
            patch.object(_SharedNEC2, "prepare", wraps=solver.prepare) as prepare,
        ):
            actual = solver.simulate(data)
            prepare.assert_called_once()
            self.assertTrue(actual.artifacts["PLTDAT.NEC"])
            self.assertEqual(actual.artifacts, expected.artifacts)
            for layout in ("nec2d", "nec1981"):
                self.assertEqual(_report_rows(actual, layout), _report_rows(expected, layout))
            np.testing.assert_allclose(
                actual.results[0].observations[0].values,
                expected.results[0].observations[0].values,
                rtol=1e-10,
                atol=1e-12,
            )

    def test_late_save_has_its_own_geometry_and_no_excitation(self):
        program = antsolve.parse_program(WIRE + FEED + "NX\n" + WIRE + "WG\nEN\n")
        for solver, k in ((NEC2(), 2), (Galerkin(), 1)):
            with (
                self.subTest(solver=solver),
                patch("antsolve.backend.execute", side_effect=AssertionError),
            ):
                first, second = solver.execute(program, subdivisions=k)
                self.assertIsInstance(first, antsolve.Result)
                self.assertIsInstance(second, antsolve.GreenResult)
                self.assertIs(second.execution, program.executions[-1])
                self.assertEqual(second.solver, solver.name)
                self.assertEqual(second.file.model.sources, ())
                self.assertIsNot(first.solution.geometry, second.geometry)

    def test_one_field_sample_cannot_silently_fill_a_batch(self):
        data = WIRE + FEED + NEAR + "EN\n"
        malformed = np.zeros((1, 3), dtype=np.complex128)
        with (
            patch.object(backend, "project_nec2", return_value=malformed),
            self.assertRaisesRegex(antsolve.Unsupported, "field vector per observation") as error,
        ):
            antsolve.compat.simulate(data)
        self.assertEqual(error.exception.code, "NE")

    def test_source_free_save_and_continuation(self):
        data = WIRE + "WG\nNX\nCE Restart\nGF\nGE\n" + FEED + "EN\n"
        stream = antsolve.compat.execute(antsolve.parse_program(data))
        with patch.object(backend, "_solve", side_effect=AssertionError("unrequested drive")):
            save = next(stream)
        self.assertIsInstance(save, antsolve.GreenResult)
        self.assertEqual(save.execution.model.sources, ())
        (continuation,) = stream
        self.assertEqual(continuation.added_unknowns, 0)
        (regular,) = antsolve.compat.simulate(WIRE + FEED + "EN\n").results
        np.testing.assert_allclose(continuation.impedances, regular.impedances)

    def test_intervening_save_preserves_the_bound_response(self):
        control = antsolve.compat.simulate(WIRE + FEED + NEAR + "EN\n")
        with patch.object(backend, "prepare", wraps=backend.prepare) as builds:
            run = antsolve.compat.simulate(WIRE + FEED + "WG\n" + NEAR + "EN\n")
            builds.assert_called_once()
        drive, save, near = run.actions
        self.assertIsInstance(save, antsolve.GreenResult)
        self.assertIs(near.solution, drive.solution)
        np.testing.assert_array_equal(
            near.observations[0].values,
            control.results[-1].observations[0].values,
        )
