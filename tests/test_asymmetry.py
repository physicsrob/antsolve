"""NETWK diagnostic on ordinary wire networks and trusted historical reports."""

import json
import math
import os
import unittest
from dataclasses import replace
from pathlib import Path

import torch

from compatibility.acceptance import compare
from compatibility.acceptance.inventory import PROFILES, fixtures
from compatibility.asymmetry_reports import validate
from compatibility.fortran.build import sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lifetimes import EVIDENCE, deck
from compatibility.network_reports import read_report
from antsolve.compat import simulate
from antsolve.listing.solution import asymmetry_records
from antsolve.networks import Asymmetry, _asymmetry, solve_network
from tests.test_network_adapter import fixture, prepare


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

    def test_reader_requires_correct_pair_placement_and_precision(self):
        listing = simulate(deck("mixed"), dialect="fixed-bz").listing
        report = validate(read_report(listing))
        (table,) = [t for t in report.tables if t.kind == "asymmetry"]
        self.assertEqual(table.identity, (1, 4, "RP", 299.8, "asymmetry"))
        self.assertEqual(table.rows[0][:2], (11, 4))
        self.assertIn(("asymmetry", 108), report.layout)
        self.assertIn(("asymmetry", 38), report.layout)
        first, second = [line for line in listing.splitlines() if "RELATIVE ASYMMETRY" in line]
        missing = listing.replace(first + "\n" + second, "")
        self.assertFalse(compare(missing, missing).passed)
        for altered in (
            listing.replace(first, ""),
            listing.replace(second, ""),
            listing.replace(first, first.replace("   11 AND    4", "    4 AND   11")),
            listing.replace(first, first.replace("   11 AND", "   12 AND")),
            listing.replace(second, second[:-1]),
            listing.replace(second, second + "\n" + second),
            listing.replace(second, second[:-10] + " 9.000E+00"),
            listing.replace(first, "\n" + first),
        ):
            with self.assertRaises(ValueError):
                validate(read_report(altered))

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "requires archived native reports")
    def test_historical_controls(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for case in fixtures("public", names=("guide05",)):
            data, original = case.load(root)
            run = simulate(data, dialect=PROFILES[case.profile][0])
            (result,) = run.results
            self.assertIn("\n".join(asymmetry_records(result.solution.asymmetry)), original)
            score = compare(original, run.listing)
            self.assertTrue(score.passed, score.note)
        selected = 0
        for row in map(json.loads, EVIDENCE.read_text("ascii").splitlines()):
            case, exe = row["case"], row["program"]
            if case not in (
                "mixed",
                "drive",
                "sweep",
                "unconnected",
                "cancel_nt",
                "cancel_tl",
                "clear",
            ):
                continue
            selected += 1
            directory = root / "lifetimes" / case / exe
            source = deck(case)
            self.assertEqual(sha(source), row["input_sha256"])
            printed = exe == "nec"
            native = (directory / ("nec.stdout" if printed else "case.out")).read_text("ascii")
            self.assertEqual(listing_hash(native), row["listing_sha256"])
            run = simulate(source, dialect="fixed-bz", layout="nec1981" if printed else "nec2d")
            score = compare(native, run.listing)
            self.assertTrue(score.passed, score.note)
        self.assertEqual(selected, 14)
