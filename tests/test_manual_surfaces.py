"""End-to-end NEC-2 guide examples 6 and 9 plus CP restart behavior."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility.acceptance import compare
from compatibility.surface_reports import read_report
from necneo import DeckError, Unsupported, parse_program, simulate
from tests.test_incident import PUBLIC

DIPOLES = """CE Parallel dipoles
GW 1 7 0 0 -.2 0 0 .2 .001
GW 2 7 .35 0 -.2 .35 0 .2 .001
GE
FR 0 1 0 0 300
"""
PAIR = "CP 1 4 2 4\n"
FIRST = "EX 0 1 4 0 1\nXQ\n"
SECOND = "EX 0 2 4 0 1\nXQ\n"


class ManualExamples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cylinder = simulate((PUBLIC / "guide06.nec").read_bytes())
        cls.sphere = simulate((PUBLIC / "guide09.nec").read_bytes())

    def test_cylinder_two_wire_contacts_and_ordered_coupling(self):
        first, second = self.cylinder.results
        model = first.execution.model
        self.assertEqual(model.patch_connections, ((5, -1, 2), (1, -1, 52)))
        self.assertEqual((model.n, len(model.patches), model.cell_unknowns), (9, 56, 121))
        self.assertEqual(first.coupling, ())
        self.assertFalse(second.execution.matrix_setup)
        self.assertTrue(second.execution.new_solution)
        np.testing.assert_allclose(
            [first.impedances[0], second.impedances[0]],
            [17.7928 - 117.909j, 54.9252 + 25.2703j],
            rtol=5e-6,
        )
        (pair,) = second.coupling
        self.assertEqual((pair.first, pair.second), ((1, 1, 1), (2, 1, 5)))
        self.assertAlmostEqual(pair.db, -13.709, delta=0.00051)
        self.assertAlmostEqual(pair.load_impedance, 55.8248 - 20.6383j, delta=0.000075)
        self.assertAlmostEqual(pair.input_impedance, 18.2293 - 116.438j, delta=0.00051)
        self.assertIn("LABELS", self.cylinder.listing)
        self.assertIn("LABLES", self.cylinder.render(layout="nec1981"))

    def test_sphere_symmetry_and_six_near_field_scans(self):
        first, *rest = self.sphere.results
        model = first.execution.model
        self.assertEqual(
            (model.symmetry, model.cell_patches, model.cell_unknowns, model.unknowns),
            (2, 10, 20, 160),
        )
        self.assertTrue(all(r.solution is first.solution for r in rest))
        self.assertEqual(
            [r.observations[0].grid.kind for r in self.sphere.results],
            ["RP", "RP", "NE", "NE", "NE", "NH", "NH", "NH"],
        )
        for r in rest[1:4]:
            self.assertAlmostEqual(abs(r.observations[0].values[0, 2]), 0.99619, delta=5.1e-6)
        for r in rest[4:]:
            self.assertAlmostEqual(abs(r.observations[0].values[0, 1]), 0.0022789, delta=5.1e-8)
        self.assertNotIn("MATRIX FILE STORAGE", self.sphere.render(layout="nec1981"))
        self.assertEqual(
            len([t for t in read_report(self.sphere.listing).tables if t.kind == "incident"]), 1
        )

    def test_coupling_is_verified_beyond_layout(self):
        text = self.cylinder.listing
        row = next(s for s in text.splitlines() if "-13.709" in s)
        self.assertTrue(compare(text, text).passed)
        for change in (
            "",
            row + chr(10) + row,
            row.replace("-13.709", "-12.709"),
            row.replace("5.58248", "5.66248"),
            row.replace("1.82293", "1.83293"),
            row.replace("    5  ", "    7  ", 1),
        ):
            with self.subTest(change=change):
                self.assertNotEqual(change, row)
                self.assertFalse(compare(text, text.replace(row, change)).passed)

    def test_reject_unsupported_transforms_and_symmetry(self):
        for deck in (
            "CE\nGW 1 3 0 0 -.2 0 0 .2 .001\nGR 1 2\nGE\nEX 0 1 2\nXQ\nEN\n",
            (PUBLIC / "guide09.nec").read_text("ascii").replace("GE\n", "GE 1\n"),
        ):
            with self.assertRaises(Unsupported):
                parse_program(deck)


class CouplingSequence(unittest.TestCase):
    def test_reuse_and_nonmatching_drives_do_not_complete_a_group(self):
        extra = "RP 0 1 1 0 80 0\n"
        commands = PAIR + SECOND + FIRST + extra + SECOND + extra
        with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as factor:
            run = simulate(DIPOLES + commands + "EN\n")
        self.assertEqual(factor.call_count, 1)
        self.assertEqual([len(r.coupling) for r in run.results], [0, 0, 0, 1, 0])
        self.assertEqual(
            len([t for t in read_report(run.listing).tables if t.kind == "coupling"]), 1
        )
        self.assertIs(run.results[-2].solution, run.results[-1].solution)

    def test_new_cp_group_and_nx_restart(self):
        commands = PAIR + FIRST + "CP 2 4\nCP 0 4\n" + SECOND + FIRST
        run = simulate(DIPOLES + commands + "NX\n" + DIPOLES + FIRST + SECOND + "EN\n")
        self.assertEqual([len(r.coupling) for r in run.results], [0, 0, 1, 0, 0])
        (pair,) = run.results[2].coupling
        self.assertEqual((pair.first, pair.second), ((2, 4, 11), (0, 4, 4)))
        self.assertTrue(compare(run.listing, run.listing).passed)

    def test_complex_voltage_is_divided_out(self):
        dr = PAIR + FIRST + SECOND
        a = simulate(DIPOLES + dr + "EN\n")
        b = simulate(DIPOLES + dr.replace(" 0 1\nXQ", " 0 -1.5 2\nXQ") + "EN\n")
        self.assertNotEqual(
            a.results[0].solution.ports[0].voltage, b.results[0].solution.ports[0].voltage
        )
        self.assertAlmostEqual(
            a.results[-1].coupling[0].db, b.results[-1].coupling[0].db, places=10
        )

    def test_cp_cancellation_and_incomplete_groups(self):
        for commands in (PAIR + SECOND, PAIR + FIRST, PAIR + FIRST + "CP\n" + SECOND):
            run = simulate(DIPOLES + commands + "EN\n")
            self.assertFalse(any(r.coupling for r in run.results))
            self.assertNotIn("ISOLATION DATA", run.listing)

    def test_invalid_or_ambiguous_cp_groups(self):
        for commands in (
            "CP 1 4 0 4\n" + FIRST,
            "CP 1 4 3 4\n" + FIRST,
            "CP 1 4\n" + FIRST,
            "CP 1 1 1 2\nCP 1 3 1 4\nCP 1 5 1 6\n" + FIRST,
            PAIR + FIRST + "FR 0 1 0 0 330\n" + SECOND,
            PAIR + FIRST + SECOND + FIRST,
        ):
            with self.subTest(commands=commands), self.assertRaises(DeckError):
                simulate(DIPOLES + commands + "EN\n")
