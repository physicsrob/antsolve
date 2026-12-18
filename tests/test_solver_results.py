"""Provenance follows the physical calculation through every output path."""

from dataclasses import replace
from pathlib import Path
import pickle
import unittest

import necneo
from necneo.products import collect
from necneo.writer import records
from experiments.solvers import Galerkin, NEC2
from experiments.solvers.replay import _untimed

GEOMETRY = """CE Test
GW 1 7 0 0 -.25 0 0 .25 .001
GE 0 1
"""
PLOT = GEOMETRY + """EX 0 1 4 0 1
XQ
PL 3 1 1
RP 0 3 1 1500 0 0 45 0
EN
"""
PUBLIC = Path(__file__).resolve().parents[1] / "compatibility/models/free"


class ResultIdentity(unittest.TestCase):
    def test_same_installed_types_in_memory_and_on_transfer(self):
        for solver in (NEC2(), Galerkin()):
            for parts in (1, (1,) * 7, 2, (1, 2, 3, 1, 2, 1, 1)):
                with self.subTest(solver=solver.name, parts=parts):
                    run = solver.simulate(PLOT, subdivisions=parts)
                    self.assertIs(type(run), necneo.Run)
                    self.assertEqual((run.solver, run.subdivisions), (solver.name, parts))
                    self.assertTrue(all(type(r) is necneo.Result for r in run.actions))
                    self.assertTrue(
                        all((r.solver, r.subdivisions) == (solver.name, parts) for r in run.actions)
                    )
                    stream = solver.execute(run.program, subdivisions=parts)
                    text = "\n".join(records(run.program, stream, run.layout))
                    self.assertEqual(_untimed(text), _untimed(run.listing))
                    self.assertEqual(set(run.artifacts), {"fort.8", "PLTDAT.NEC"})
                    for layout in ("nec2d", "nec1981"):
                        rendered = run.render(layout=layout)
                        self.assertEqual(
                            "APPROXIMATE INTEGRATION EMPLOYED" in rendered, solver.name == "nec2"
                        )
                        self.assertEqual(
                            " experiment" in rendered,
                            solver.name != "nec2" or parts not in (1, (1,) * 7),
                        )
                    data = pickle.dumps(run, protocol=4)
                    self.assertNotIn(b"experiments.solvers", data)
                    restored = pickle.loads(data)
                    self.assertIs(type(restored), necneo.Run)
                    self.assertEqual(restored.artifacts, run.artifacts)
                    self.assertEqual(restored.listing, run.listing)
                    self.assertEqual((restored.solver, restored.subdivisions), (solver.name, parts))

    def test_cannot_mix_results_on_the_same_parsed_program(self):
        run = NEC2().simulate(PLOT)
        for other in (Galerkin().execute(run.program), NEC2().execute(run.program, subdivisions=2)):
            first, second = other
            self.assertIs(first.execution, run.actions[0].execution)
            self.assertIs(second.execution, run.actions[1].execution)
            mixed = run.actions[0], second
            with self.assertRaisesRegex(ValueError, "mismatched solver"):
                replace(run, actions=mixed)
            with self.assertRaisesRegex(ValueError, "mismatched solver"):
                list(records(run.program, iter(mixed), run.layout))
            with self.assertRaisesRegex(ValueError, "mismatched solver"):
                collect(run.program, iter(mixed))

    def test_geometry_only_programs_keep_metadata_without_any_result(self):
        run = Galerkin().simulate(GEOMETRY + "EN\n", subdivisions=2)
        self.assertEqual(run.actions, ())
        copy = pickle.loads(pickle.dumps(run))
        self.assertEqual((copy.solver, copy.subdivisions), ("galerkin", 2))
        self.assertIn("galerkin experiment", copy.render(layout="nec1981"))
        self.assertIn("fort.8", copy.artifacts)

    def test_saved_structure_has_method_metadata_even_without_a_drive(self):
        data = (PUBLIC / "guide10.nec").read_bytes()
        run = NEC2().simulate(data)
        self.assertIs(type(run.saves[0]), necneo.GreenResult)
        self.assertEqual(run.saves[0].solver, "nec2")
        self.assertIn("NGF2D.NEC", run.artifacts)
        self.assertIs(type(run.results[0]), necneo.Result)
