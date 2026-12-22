"""Plane-wave execution, reuse and normalization on independent public examples."""

from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility.surface_reports import read_report
from antsolve import PlaneWave, Unsupported, parse_program
from antsolve.compat import simulate
from tests.test_mixed import example

WIRE = "CE\nGW 1 7 0 0 -.2 0 0 .2 .001\nGE\n"
PUBLIC = Path(__file__).resolve().parents[1] / "compatibility" / "models" / "free"


class IncidentBackend(unittest.TestCase):
    def test_cube_no_feed_or_power_budget_and_shared_fields(self):
        run = simulate(example(1))
        near, far = run.results
        self.assertIs(near.solution, far.solution)
        self.assertEqual(near.execution.incident, PlaneWave(1, 90, 0, 0, 0))
        self.assertEqual(near.impedances, ())
        self.assertIsNone(near.solution.accepted)
        self.assertIsNone(near.solution.radiated)
        self.assertEqual(near.solution.currents.shape, (0,))
        self.assertEqual(near.solution.patch_currents.shape, (54, 3))
        self.assertNotIn("POWER BUDGET", run.listing)
        self.assertEqual(near.observations[0].values.shape, (81, 3))
        np.testing.assert_allclose(
            abs(near.observations[0].values[0]), (0.13619, 0.13858, 0.20070), atol=5.1e-6
        )
        self.assertAlmostEqual(far.observations[0].pattern.total_db[0], -6.71, delta=0.0051)
        self.assertEqual(
            [t.kind for t in read_report(run.listing).tables],
            ["patch", "frequency", "incident", "patch_current", "NE", "RP"],
        )

    def test_three_incidents_share_one_factorization(self):
        with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as factor:
            results = simulate(example(2)).results
            self.assertEqual(factor.call_count, 1)
        self.assertEqual([r.execution.incident.theta for r in results], [30, 60, 90])
        self.assertEqual([r.execution.matrix_setup for r in results], [True, False, False])
        np.testing.assert_allclose(
            [abs(r.observations[0].values[0, 0]) for r in results],
            [0.140087, 0.0883585, 0.0253712],
            rtol=5e-6,
        )

    def test_elliptic_incident_scattering_normalization(self):
        (result,) = simulate(example(3)).results
        self.assertEqual(result.execution.incident, PlaneWave(2, 45, 30, 0, 1))
        obs = result.observations[0]
        np.testing.assert_allclose(abs(obs.values[0]), (0.198619, 0.227691), rtol=5e-6)
        self.assertAlmostEqual(obs.pattern.total_db[0], -2.41, delta=0.0051)
        self.assertAlmostEqual(obs.pattern.axial_ratio[0], 0.68148, delta=5.1e-6)

    def test_wire_jobs_ground_changes_and_independent_currents(self):
        run = simulate((PUBLIC / "guide07-08.nec").read_bytes())
        self.assertEqual([r.execution.job for r in run.results], [1, 1, 1, 1, 2, 2])
        self.assertEqual(
            [r.execution.matrix_setup for r in run.results], [True, False, True, True, True, False]
        )
        self.assertEqual([r.execution.model.ground for r in run.results], [-1, -1, 1, 0, -1, -1])
        np.testing.assert_allclose(
            [r.solution.currents[0] for r in run.results],
            [
                -0.00088823 + 0.0025672j,
                -0.014018 - 0.026706j,
                0.0096565 - 0.022201j,
                -0.0074247 - 0.023607j,
                0.0014997 + 0.0046949j,
                0.0021952 + 0.0036163j,
            ],
            rtol=4e-5,
        )
        self.assertEqual([len(r.observations[0].points) for r in run.results], [2, 2, 19, 19, 1, 1])

    def test_frequency_and_incidence_order(self):
        run = simulate(WIRE + "FR 0 2 0 0 200 10\nEX 3 2 2 0 10 30 20 5 10 .5\nRP 0 1 1 0 30\nEN\n")
        self.assertEqual(
            [
                (r.frequency_mhz, r.execution.incident.theta, r.execution.incident.phi)
                for r in run.results
            ],
            [(freq, theta, phi) for freq in (200, 210) for phi in (30, 40) for theta in (10, 15)],
        )
        self.assertEqual(sum(e.matrix_setup for e in run.program.executions), 2)
        self.assertEqual(
            len([t for t in read_report(run.listing).tables if t.kind == "incident"]), 8
        )

    def test_voltage_and_incident_drives_in_separate_groups(self):
        run = simulate(WIRE + "EX 0 1 4\nXQ\nEX 3 1 1 0 60 0 0 0 0 .25\nXQ\nEX 0 1 4\nXQ\nEN\n")
        first, wave, last = run.results
        self.assertTrue(first.impedances)
        self.assertEqual(first.impedances, last.impedances)
        self.assertFalse(wave.impedances)
        self.assertEqual(wave.execution.incident.kind, 3)
        self.assertIsNone(last.execution.incident)
        self.assertEqual(sum(r.execution.matrix_setup for r in run.results), 1)

    def test_unverified_combinations_are_explicit(self):
        for spec in [
            "EX 1 1 1 10\nXQ",
            "EX 1 2 1\nNE 0 1 1 1 .5",
            "EX 1 2 1\nXQ\nRP 0 1 1",
            "NT 1 1 1 3 1\nEX 1 1 1\nXQ",
            "EX 2 1 1\nEX 0 1 4\nXQ",
            "EX 1 1000 1000\nXQ",
        ]:
            with self.subTest(spec=spec), self.assertRaises(Unsupported):
                parse_program(WIRE + spec + "\nEN\n")
