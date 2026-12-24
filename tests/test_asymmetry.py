"""NETWK diagnostic on ordinary wire networks and trusted historical reports."""

import math
import unittest
from dataclasses import replace

import torch

from antsolve.compat import simulate
from antsolve.listing.solution import asymmetry_records
from antsolve.networks import Asymmetry, _asymmetry, solve_network
from tests.fixtures.circuits import fixture, prepare
from tests.fixtures.lifetimes import deck


class AsymmetryTests(unittest.TestCase):
    def test_later_terminal_observed_and_earlier_terminal_driven(self):
        # Matrix node order is 3, 6, 9. Declaration order is 6, 9, 3.
        # The three relative differences are 0.5, 0.25, 0.0 respectively.
        loc = {3: 0, 6: 1, 9: 2}
        wire = torch.tensor([[2, 4, 1], [3, 2, 1j], [1, 2j, 2]], dtype=torch.complex128)
        result = _asymmetry(wire, (6, 9, 3), loc)
        self.assertEqual(result, Asymmetry(9, 6, 0.5, math.sqrt(0.3125 / 3)))
        reverse = _asymmetry(wire, (3, 9, 6), loc)
        self.assertEqual((reverse.first, reverse.second, reverse.maximum), (6, 9, 1.0))

    def test_exact_zero_ties_and_undefined_ratios(self):
        loc = {1: 0, 2: 1, 3: 2}
        wire = torch.ones((3, 3), dtype=torch.complex128)
        result = _asymmetry(wire, (1, 2, 3), loc)
        self.assertEqual(result, Asymmetry(3, 2, 0, 0))
        self.assertIn("0.000E+00", list(asymmetry_records(result))[1])
        self.assertEqual(list(asymmetry_records(None)), [])
        for value in (0, math.nan):
            wire[1, 0] = value
            with self.assertRaises(ArithmeticError):
                _asymmetry(wire, (1, 2, 3), loc)

    def test_lpda_unmodified_wire_response(self):
        model, networks = fixture("manual5")
        args = prepare(model)
        factors = torch.linalg.lu_factor(args[-1])
        ordinary = solve_network(*args, networks, factors=factors)
        checked = solve_network(*args, networks, factors=factors, asymmetry=True)
        self.assertIsNone(ordinary.asymmetry)
        torch.testing.assert_close(ordinary.wire_current, checked.wire_current, atol=0, rtol=0)
        a = checked.asymmetry
        self.assertEqual((a.first, a.second), (65, 23))
        self.assertEqual((f"{a.maximum:.3E}", f"{a.rms:.3E}"), ("1.073E-02", "5.722E-03"))
        modified = replace(networks[-1], values=(*networks[-1].values[:4], 0.01, 0.0))
        changed = solve_network(*args, (*networks[:-1], modified), factors=factors, asymmetry=True)
        self.assertEqual(changed.asymmetry, a)
        self.assertFalse(torch.equal(checked.source_current, changed.source_current))

    def test_wire_order_includes_driven_and_external_nodes(self):
        model, cards = fixture()
        for sources in (((2, 11, 0.7j), (1, 11, 1.0)), ((1, 5, 1.0),)):
            with self.subTest(sources=sources):
                p, g, basis, matrix = prepare(replace(model, sources=sources))
                result = solve_network(p, g, basis, matrix, cards, asymmetry=True)
                # Independent unit-field solves in declaration order, then
                # source-only nodes. Divide by the driven segment length.
                order = (11, 32) if len(sources) == 2 else (11, 32, 5)
                ix = [s - 1 for s in order]
                y = []
                for j in ix:
                    drive = matrix.new_zeros(p.n)
                    drive[j] = 1.0
                    a, _, c = p.currents(g, basis, torch.linalg.solve(matrix, drive))
                    y.append((a[ix] + c[ix]) / (g.length[j] * g.wavelength))
                errors = [
                    (float(abs((y[j][i] - y[i][j]) / y[j][i])), order[i], order[j])
                    for i in range(len(order))
                    for j in range(i)
                ]
                maximum, first, second = max(errors)
                self.assertEqual((result.asymmetry.first, result.asymmetry.second), (first, second))
                self.assertAlmostEqual(result.asymmetry.maximum, maximum, delta=1e-10)

    def test_asymmetry_diagnostic_order_and_precision(self):
        run = simulate(deck("mixed"), dialect="fixed-bz")
        lines = [line for line in run.listing.splitlines() if "RELATIVE ASYMMETRY" in line]
        self.assertEqual([len(line) for line in lines], [108, 38])
        self.assertIn("   11 AND    4", lines[0])
        self.assertIn("\n".join(lines), run.listing)
        first = run.listing.index(lines[0])
        self.assertLess(run.listing.index("   RP "), first)
        self.assertLess(first, run.listing.index("ANTENNA INPUT PARAMETERS"))
