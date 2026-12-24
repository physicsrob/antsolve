"""A single explicit boundary between current and historical calculations."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from antsolve import NEC2, DefaultSolver, compat, design
from tests.fixtures.antennas import dipole
from tests.fixtures.ngf import DIPOLE, FEED, READ, SAVE


class PublicModes(unittest.TestCase):
    def test_default_decks_and_designs_use_one_method(self):
        self.assertIs(antsolve.solvers.DefaultSolver, DefaultSolver)
        self.assertIs(type(antsolve.simulate.__self__), DefaultSolver)
        self.assertIs(antsolve.simulate.__self__, design.solve.__self__)
        self.assertIs(type(compat.simulate.__self__), NEC2)
        self.assertIs(antsolve.Galerkin, DefaultSolver)
        data = DIPOLE + FEED + "EN\n"
        program = antsolve.parse_program(data)
        with patch(
            "antsolve.backend.execute", side_effect=AssertionError("entered compatibility mode")
        ):
            for parts in (1, 2):
                (direct,) = DefaultSolver().simulate(data, subdivisions=parts).results
                batch = antsolve.simulate(data, subdivisions=parts)
                (stream,) = antsolve.execute(program, subdivisions=parts)
                for actual in (stream, batch.results[0]):
                    self.assertEqual(actual.solver, "default")
                    np.testing.assert_array_equal(actual.impedances, direct.impedances)
                self.assertIn("Antsolve, default solver", batch.listing)
                self.assertNotIn("experiment", batch.listing.lower())
                kw = dict(frequency_hz=300e6, max_length_m=0.04, subdivisions=parts)
                expected = DefaultSolver().solve(*dipole(), **kw)
                actual = design.solve(*dipole(), **kw)
                self.assertEqual(actual.solver, "default")
                torch.testing.assert_close(actual.impedance_ohm, expected.impedance_ohm)
        self.assertGreater(
            abs(
                compat.simulate(data).results[0].impedances[0]
                - antsolve.simulate(data).results[0].impedances[0]
            ),
            0.1,
        )

    def test_explicit_compatibility_and_restart_ownership(self):
        for api, method, foreign in (
            (compat, NEC2(), antsolve),
            (antsolve, DefaultSolver(), compat),
        ):
            with self.subTest(method=method.name):
                run = api.simulate(SAVE)
                blob = run.artifacts["NGF2D.NEC"]
                self.assertEqual(blob, method.simulate(SAVE).artifacts["NGF2D.NEC"])
                saved = api.read_green(blob)
                self.assertEqual(saved.native, api is compat)
                with self.assertRaisesRegex(ValueError, "cannot import"):
                    foreign.read_green(blob)
                (restored,) = api.simulate(READ, green=saved).results
                (fresh,) = api.execute(antsolve.parse_program(DIPOLE + FEED + "EN\n"))
                self.assertEqual(fresh.solver, method.name)
                np.testing.assert_allclose(fresh.impedances, restored.impedances, rtol=1e-12)
        self.assertEqual(
            compat.solve(*dipole(), frequency_hz=300e6, max_length_m=0.04).solver, "nec2"
        )
