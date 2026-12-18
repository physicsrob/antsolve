"""One solver per chronological program. Exercise reuse, files and fail-closed behavior."""

from dataclasses import replace
from pathlib import Path
import pickle
import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility import frozen
from experiments.design.antennas import dipole
from experiments.solvers import NEC2, Galerkin
from experiments.solvers import kernels
from experiments.solvers.replay import _untimed
import necneo
from necneo.design import Soil, mesh_for

MODELS = Path(__file__).resolve().parents[1] / "benchmarks/models"
BASE = (MODELS / "half.nec").read_text().split("EX ")[0]
SEQUENCE = BASE + """EX 0 1 11 0 1.
XQ
NE 0 1 1 1 .1 .2 .3
NH 0 1 1 1 .1 .2 .3
EX 0 1 9 0 .5 .4
RP 0 3 2 0 0. 0. 30. 45.
FR 0 2 0 0 301. 5.
EX 0 1 11 1 1. 0. 50.
RP 0 3 2 0 0. 0. 30. 45.
EN
"""


class ProgramContract(unittest.TestCase):
    def test_factor_reuse_and_observations(self):
        program = necneo.parse_program(SEQUENCE)
        for solver, method in ((NEC2(), kernels.Collocation), (Galerkin(), kernels.Integrated)):
            with self.subTest(solver=solver.name):
                with (
                    patch.object(type(solver), "prepare", wraps=solver.prepare) as builds,
                    patch.object(
                        method, "excite", autospec=True, side_effect=method.excite
                    ) as drives,
                ):
                    results = tuple(solver.execute(program, subdivisions=2))
                    self.assertEqual(
                        (builds.call_count, drives.call_count, len(results)), (3, 4, 6)
                    )
                self.assertEqual([r.solver for r in results], [solver.name] * 6)
                for result, action in zip(results, program.executions, strict=True):
                    self.assertIs(result.execution, action)
                    self.assertEqual(result.subdivisions, 2)
                self.assertIs(results[0].solution, results[1].solution)
                self.assertIs(results[0].solution, results[2].solution)
                self.assertIsNot(results[0].solution, results[3].solution)
                self.assertEqual(results[3].solution.ports[0].segment, 9)
                self.assertEqual(results[3].solution.ports[0].voltage, 0.5 + 0.4j)
                self.assertEqual(results[3].solution.fill_seconds, 0.0)
                self.assertEqual(results[-1].impedance_sweep.frequencies_mhz, (301.0, 306.0))
                self.assertEqual(
                    results[-1].impedance_sweep.impedances,
                    tuple(r.impedances[0] for r in results[-2:]),
                )
                other = tuple(solver.execute(program, subdivisions=2))
                self.assertIsNot(other[0].solution, results[0].solution)

    def test_program_is_checked_before_any_numerical_work(self):
        for extra in [
            "GN 2 0 0 0 13 .005",
            "EK",
            "KH 0 0 0 0 3",
            "TL 1 2 1 4 50 .15",
            "NT 1 2 1 4 .1 0 .001 0 .1",
            "CP 1 11 1 4",
        ]:
            second = (
                BASE.replace("-0.25 0.0 0.0 0.25", "0.25 0.0 0.0 0.75")
                + extra
                + "\nEX 0 1 11 0 1\nXQ\nEN\n"
            )
            program = necneo.parse_program(SEQUENCE.replace("EN\n", "NX\n") + second)
            with (
                self.subTest(extra=extra),
                patch.object(Galerkin, "prepare", side_effect=AssertionError),
                patch("necneo.execute", side_effect=AssertionError),
            ):
                with self.assertRaises(necneo.Unsupported) as failure:
                    next(Galerkin().execute(program))
                self.assertIs(failure.exception.card, program.executions[-1].trigger)

    def test_saved_factors_stay_with_the_original_method(self):
        for dialect in ("free", "fixed-bz"):
            deck = frozen.writer(True)
            run = NEC2().simulate(deck, dialect=dialect)
            self.assertEqual(run.saves[0].solver, "nec2")
            self.assertTrue(run.artifacts)
            with self.assertRaisesRegex(necneo.Unsupported, "WG/GF"):
                Galerkin().simulate(deck, dialect=dialect)
            with self.assertRaisesRegex(ValueError, "cannot import"):
                Galerkin().simulate(frozen.deck("bare"), dialect=dialect, green=run.saves[0].file)
            with self.assertRaisesRegex(necneo.Unsupported, "WG/GF"):
                next(
                    Galerkin().execute(
                        necneo.parse_program(
                            frozen.deck("bare"), dialect=dialect, green=run.saves[0].file
                        )
                    )
                )

    def test_immutable_outputs_keep_the_solver_after_transfer(self):
        deck = BASE + "EX 0 1 11 0 1\nPL 1 1 0 0\nRP 0 3 2 0 0. 0. 30. 45.\nEN\n"
        for solver in (NEC2(), Galerkin()):
            run = solver.simulate(deck)
            self.assertIn("PLTDAT.NEC", run.artifacts)
            self.assertEqual(len(run.artifacts["PLTDAT.NEC"].splitlines()), 21)
            if solver.name == "nec2":
                original = necneo.simulate(deck)
                self.assertEqual(_untimed(run.listing), _untimed(original.listing))
                self.assertEqual(run.artifacts, original.artifacts)
            else:
                self.assertIn("galerkin experiment", run.listing)
                self.assertNotIn("APPROXIMATE INTEGRATION EMPLOYED", run.listing)
            with patch.object(type(solver), "prepare", side_effect=AssertionError):
                copy = pickle.loads(pickle.dumps(run, protocol=4))
                self.assertEqual(copy.solver, solver.name)
                self.assertEqual(copy.results[0].solver, solver.name)
                self.assertEqual(copy.listing, run.listing)
                self.assertIn("RADIATION PATTERNS", copy.render(layout="nec1981"))
                self.assertEqual(copy.artifacts, run.artifacts)
                fields = copy.results[0].observations[0]
                self.assertFalse(fields.values.flags.writeable)
                self.assertFalse(fields.pattern.total_db.flags.writeable)
                np.testing.assert_equal(fields.values, run.results[0].observations[0].values)

    def test_subdivisions_are_explicit_and_validated(self):
        data = (MODELS / "half.nec").read_bytes()
        args = dipole()
        mesh = mesh_for(*args, counts={"lower": (10,), "upper": (10,)})
        for solver in (NEC2(), Galerkin()):
            for bad in (
                0,
                True,
                1.5,
                (),
                (1,) * 20,
                (1,) * 20 + (False,),
                [1],
                np.uint64(2**63),
                196,
            ):
                with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "subdiv"):
                    solver.simulate(data, subdivisions=bad)
                with self.assertRaisesRegex(ValueError, "subdiv"):
                    solver.solve(*args, mesh=mesh, frequency_hz=300e6, subdivisions=bad)
            whole = solver.simulate(data, subdivisions=np.int32(2))
            self.assertEqual(whole.subdivisions, 2)
            self.assertEqual(whole.program.source, data)
            self.assertEqual(len(whole.results[0].solution.currents), 21)
            with self.assertRaises(AttributeError):
                solver.name = "different"

    def test_no_fallback_or_electrical_changes_on_rejection(self):
        # Even an all-ones tuple means an unmodified historical calculation.
        data = (MODELS / "loaded.nec").read_bytes()
        base = necneo.simulate(data)
        run = NEC2().simulate(data, subdivisions=(1,) * 21)
        self.assertEqual(_untimed(run.listing), _untimed(base.listing))
        with patch("necneo.execute", side_effect=AssertionError):
            run = NEC2().simulate(data.replace(b"LD 0 ", b"LD 2 "), subdivisions=2)
        self.assertGreater(run.results[0].solution.loss, 0)
        wires, drive = dipole()
        wires["lower"] = replace(wires["lower"], radius=0.0008)
        drive = replace(drive, radius=0.001)
        with self.assertRaisesRegex(ValueError, "equal wire radii"):
            Galerkin().solve(wires, drive, frequency_hz=300e6)
        with self.assertRaisesRegex(ValueError, "clear the ground"):
            Galerkin().solve(*dipole(), ground=Soil(13, 0.005), frequency_hz=300e6)
        # No connection exists where these 1-segment wires cross. Splitting
        # them both at the crossing must fail without creating a new contact.
        crossing = """CE
GW 1 1 -.1 0 0 .1 0 0 .001
GW 2 1 0 -.1 0 0 .1 0 .001
GE 0
EX 0 1 1 0 1
XQ
EN
"""
        for solver in (NEC2(), Galerkin()):
            with self.assertRaisesRegex(necneo.Unsupported, "contact"):
                solver.simulate(crossing, subdivisions=2)

    def test_cpu_context_and_new_actions(self):
        for solver in (NEC2(), Galerkin()):
            with torch.device("meta"):
                run = solver.simulate(SEQUENCE, subdivisions=2)
                self.assertEqual(torch.empty(0).device.type, "meta")
                self.assertEqual(run.results[1].observations[0].values.shape, (1, 3))
                self.assertTrue(np.isfinite(run.results[2].observations[0].values).all())
