"""Signed power budgets and gain normalization on small wire controls."""

import os
import unittest
from unittest.mock import PropertyMock, patch

import numpy as np

from compatibility.acceptance import compare
from compatibility.contracts.probes import record
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from antsolve import Grid, Port
from antsolve.compat import simulate
from antsolve.pattern import _db, pattern
from tests.native import readers

WIRE = (
    "CE Signed\nGW  1    7        0.        0.      -.25        0.        0.       .25      .001\n"
)
DRIVE = "EX 0 1 4 0 1"
POWER = "RP 0 3 2 1001 30 10 30 60"
DIRECTIVE = "RP 0 3 2 1011 30 10 30 60"


def _deck(wires, *controls):
    cards = "".join(record(c, True) + "\n" for c in ("GE", *controls, "EN"))
    return (wires + cards).encode("ascii")


def _loaded(ohms, request):
    return _deck(WIRE, f"LD 4 1 4 4 {ohms}", DRIVE, request)


def _pair(n, request):
    # Half-metre wires, 3 mm apart. Keep both drives at the wire centers.
    other = f"GW  2{n:5d}      .003        0.      -.25      .003        0.       .25      .001\n"
    second = f"EX 0 2 {(n + 1) // 2} 0 -1"
    return _deck(WIRE + other, "EK", "FR 0 1 0 0 80", DRIVE, second, request)


CASES = {
    "single": _loaded(-200, "XQ"),
    "negative": _loaded(-200, POWER),
    "directive": _loaded(-200, DIRECTIVE),
    "positive": _loaded(-50, POWER),
    "normalized": _loaded(-200, "RP 0 3 2 1500 30 10 30 60"),
    "pair": _pair(9, POWER),
    "pair_directive": _pair(9, DIRECTIVE),
    "matched": _pair(7, POWER),
}


class SignedPower(unittest.TestCase):
    def test_signed_input_and_positive_radiated_power(self):
        run = simulate(CASES["negative"])
        (result,) = run.results
        solution = result.solution
        self.assertLess(solution.accepted, 0)
        self.assertEqual(solution.accepted, solution.ports[0].power)
        self.assertGreater(solution.radiated, 0)
        self.assertIn("EFFICIENCY    = -70.50 PERCENT", run.listing)
        gain = result.observations[0].pattern
        for column in (gain.first_db, gain.second_db, gain.total_db):
            np.testing.assert_array_equal(column, -999.99)
        self.assertAlmostEqual(gain.average_gain, -0.776814, places=6)
        directive = simulate(CASES["directive"]).results[0].observations[0].pattern
        self.assertEqual(directive.average_gain, gain.average_gain)
        self.assertAlmostEqual(directive.total_db.max(), 2.14, places=2)
        normalized = simulate(CASES["normalized"]).results[0].observations[0].pattern
        self.assertEqual(normalized.normalization_db, -999.99)
        np.testing.assert_array_equal(normalized.normalized_db, 0)
        self.assertIn("EFFICIENCY    = 252.91 PERCENT", simulate(CASES["positive"]).listing)

    def test_coupled_pair_preserves_each_power_sign_and_nonzero_fields(self):
        for name in ("pair", "pair_directive"):
            run = simulate(CASES[name])
            (result,) = run.results
            solution = result.solution
            first, second = solution.ports
            self.assertGreater(first.power, 0)
            self.assertLess(second.power, 0)
            self.assertEqual(solution.accepted, first.power + second.power)
            self.assertLess(solution.accepted, 0)
            self.assertEqual(solution.radiated, solution.accepted)
            self.assertIn("EFFICIENCY    = 100.00 PERCENT", run.listing)
            (obs,) = result.observations
            self.assertGreater(abs(obs.values).max(), 0)
            np.testing.assert_array_equal(obs.pattern.total_db, -999.99)
        self.assertGreater(simulate(CASES["matched"]).results[0].solution.accepted, 0)

    def test_gain_floor_starts_below_threshold(self):
        ratios = np.array([-1.0, 0.0, np.nextafter(1e-20, 0), 1e-20, 1.0])
        np.testing.assert_array_equal(_db(ratios), [-999.99, -999.99, -999.99, -200, 0])

    def test_invalid_denominators_fail_closed(self):
        grid = Grid("RP", (1, 1), (45, 0), (0, 0), directive=True)
        points, field = np.array([[45, 0]]), np.array([[1j, 0]])
        for invalid in (0.0, -0.0, np.nan, np.inf, -np.inf):
            with self.subTest(invalid=invalid):
                with patch.object(Port, "power", new_callable=PropertyMock, return_value=invalid):
                    with self.assertRaisesRegex(ArithmeticError, "invalid accepted power"):
                        simulate(CASES["single"])
                with self.assertRaisesRegex(ValueError, "nonzero input power"):
                    pattern(grid, points, field, invalid, 1, radiated=1)
                with self.assertRaisesRegex(ValueError, "nonzero radiated power"):
                    pattern(grid, points, field, 1, 1, radiated=invalid)

    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "needs both pinned Fortran builds")
    def test_native_listings(self):
        key = sha(b"".join(CASES.values()))
        if key != "183931cc3e7ff0c46ccf6315268f194f67b5d67e0d140af479ec49ea792d1fcf":
            raise driver.Guarded("review signed power controls before native replay")
        for dialect, reference in readers():
            for name, deck in CASES.items():
                with self.subTest(name=name, dialect=dialect):
                    ref = reference(deck)
                    run = simulate(deck, dialect=dialect)
                    score = compare(ref, run.listing, deck=deck)
                    self.assertTrue(score.passed, score.note)
                    self.assertEqual(score.changed_gain_floors, 0)
