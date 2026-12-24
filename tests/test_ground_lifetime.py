"""A SOMNEC table belongs to one program, including all of its jobs."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from antsolve import Unsupported, parse_program
from antsolve.__main__ import main
from antsolve.compat import execute, simulate
from antsolve.kernels import NEC2, Plan, somnec
from tests.fixtures.wires import GROUND_WIRE as WIRE


class GroundLifetime(unittest.TestCase):
    def test_reuse_only_within_the_historical_dielectric_tolerance(self):
        self.assertFalse(somnec.matches(1001, 1000))
        self.assertTrue(somnec.matches(1000.999, 1000))
        self.assertFalse(somnec.matches(1000 + 1j, 1000))
        small = WIRE.replace("FR 0 1 0 0 7.15", "FR 0 2 0 0 7.15 .001")
        with patch.object(somnec, "generate", wraps=somnec.generate) as make:
            run = simulate(small + "NX\n" + WIRE + "EN\n")
        make.assert_called_once_with(13, 0.005, 7.15)
        a, b, c = run.results
        self.assertEqual(a.impedances, c.impedances)
        self.assertGreater(abs(a.impedances[0] - b.impedances[0]), 0.01)
        self.assertEqual(run.listing.count("SOMMERFELD SOLUTION"), 3)

    def test_reject_incompatible_job_or_sweep_before_first_matrix(self):
        for text in (
            WIRE + "NX\n" + WIRE.replace("13 .005", "10 .005"),
            WIRE.replace("FR 0 1 0 0 7.15", "FR 0 2 0 0 7.15 .1"),
            WIRE + "GN 2 0 0 0 13 .001\nXQ\n",
        ):
            with (
                self.subTest(text=text),
                patch.object(Plan, "assemble", side_effect=AssertionError),
            ):
                with self.assertRaisesRegex(Unsupported, "single matching SOMNEC table"):
                    simulate(text + "EN\n")

    def test_solver_converts_negative_input_once_and_keeps_the_echo(self):
        negative = WIRE.replace("13 .005", "13 -3").replace(
            "FR 0 1 0 0 7.15", "FR 0 2 0 0 7.15 .001"
        )
        program = parse_program(negative + "EN\n")
        first, second = program.executions
        self.assertEqual(first.model.soil, second.model.soil)
        self.assertAlmostEqual(first.model.soil[1], 3 / (59.96 * NEC2.wavelength(7.15)))
        self.assertEqual(next(c for c in program.cards if c.code == "GN").reals[1], -3)
        direct = somnec.generate(13, -3, 0)
        run = simulate(negative + "EN\n", ground_table=direct)
        self.assertIn("-3.00000E+00", run.listing)
        self.assertIn("-2.99958E+00", run.listing)
        self.assertEqual(len(run.results), 2)

    def test_explicit_table_is_owned_during_streaming(self):
        grid = somnec.generate(13, 0.005, 7.15)
        with patch.object(somnec, "generate", side_effect=AssertionError):
            actions = execute(parse_program(WIRE + "NX\n" + WIRE + "EN\n"), ground_table=grid)
            first = next(actions)
            for region in grid.regions:
                region.fill_(complex("nan"))
            np.testing.assert_allclose(first.solution.currents, next(actions).solution.currents)
            self.assertEqual(list(actions), [])
        with self.assertRaisesRegex(ValueError, "requires GN 2"):
            simulate(WIRE.replace("GN 2", "GN 0") + "EN\n", ground_table=grid)
        with self.assertRaisesRegex(ValueError, "GroundTable"):
            simulate(WIRE + "EN\n", ground_table=b"data")
        with self.assertRaisesRegex(Unsupported, "matching SOMNEC"):
            simulate(WIRE + "EN\n", ground_table=somnec.generate(1, 0, 100))

    def test_no_finite_soil_substitution_or_runtime_files(self):
        a = simulate(WIRE + "EN\n")
        b = simulate(WIRE.replace("GN 2", "GN 0") + "EN\n")
        self.assertIn("SOMMERFELD SOLUTION", a.listing)
        self.assertNotIn("REFLECTION COEFFICIENT APPROXIMATION", a.listing)
        self.assertGreater(abs(a.results[0].impedances[0] - b.results[0].impedances[0]), 0.01)
        self.assertEqual(a.results[0].solution.patch_currents.shape, (0, 3))
        with TemporaryDirectory() as folder:
            base = Path(folder)
            deck, out = base / "test.nec", base / "test.out"
            deck.write_text(WIRE + "EN\n", encoding="ascii")
            self.assertEqual(main([str(deck), "-o", str(out)]), 0)
            self.assertEqual(set(base.iterdir()), {deck, out})
            self.assertIn("SOMMERFELD SOLUTION", out.read_text("ascii"))
