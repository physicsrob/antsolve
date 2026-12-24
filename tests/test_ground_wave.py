"""Wire fields at a physical cylindrical radius on an RP 1 grid."""

import unittest

import numpy as np

from antsolve import DeckError, parse_program
from antsolve.compat import simulate
from tests.fixtures import PUBLIC
from tests.fixtures.terrain import DIPOLE, SCAN
from tests.reference.surfaces import read_report


class GroundWaveTests(unittest.TestCase):
    def test_test299_uses_physical_electrical_range(self):
        run = simulate((PUBLIC / "test299.nec").read_bytes())
        (obs,) = run.results[0].observations
        self.assertEqual(obs.grid.mode, 1)
        self.assertIsNone(obs.pattern)
        np.testing.assert_array_equal(obs.points, [[1000, 0, 1.5]])
        self.assertAlmostEqual(abs(obs.values[0, 0]), 1.284e-9, delta=5.1e-14)
        self.assertAlmostEqual(np.angle(obs.values[0, 0], deg=True), -17.01, delta=0.0051)
        np.testing.assert_array_equal(obs.values[0, 1:], 0)
        self.assertNotIn("RADIATION PATTERNS", run.listing)
        self.assertEqual(read_report(run.listing).tables[-1].kind, "ground_wave")

    def test_norton_fields_and_reuse(self):
        run = simulate(DIPOLE + SCAN + "RP 1 0 0 0 101 45 0 0 1000\nRP 0 1 1 0 60\nEN\n")
        a, b, c = run.results
        self.assertIs(a.solution, b.solution)
        self.assertIs(b.solution, c.solution)
        self.assertIsNotNone(c.observations[0].pattern)
        self.assertEqual(b.observations[0].points.tolist(), [[1000, 45, 101]])
        (obs,) = a.observations
        np.testing.assert_array_equal(
            obs.points, [(100, p, z) for p in (15, 52.5) for z in (1.25, 2, 2.75)]
        )
        np.testing.assert_allclose(abs(obs.values[0]), [2.6900e-4, 2.4536e-5, 4.7357e-5], rtol=2e-5)
        np.testing.assert_allclose(
            np.angle(obs.values[0], deg=True), [11.75, -80.32, 148.31], atol=0.0051
        )
        for array in (obs.points, obs.values):
            self.assertFalse(array.flags.writeable)

    def test_sweep_prints_field_components(self):
        run = simulate(DIPOLE.replace("FR 0 1", "FR 0 2") + SCAN + "EN\n")
        self.assertEqual([r.frequency_mhz for r in run.results], [149.9, 159.9])
        text = run.listing
        for sample in ("2.6900E-04", "-80.32", "4.7357E-05", "148.31", "   1.25 "):
            self.assertIn(sample, text)

    def test_decline_unsupported_or_ambiguous_fields(self):
        for commands in (
            "RP 1 1 1 0 1",
            "RP 1 2 1 0 0 0 -2 0 100",
            "RP 1 1 1 1 1 0 0 0 100",
            "XQ\nGN 1\n" + SCAN,
            "XQ\nEX 1 1 1\n" + SCAN,
        ):
            with self.subTest(commands=commands), self.assertRaises(DeckError):
                parse_program(DIPOLE + commands.rstrip() + "\nEN\n")
