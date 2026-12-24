"""End-to-end tests for oriented surface currents and the mixed wire solve."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from antsolve import Unsupported, parse_program
from antsolve.compat import simulate
from antsolve.kernels import Plan, mixed
from tests.fixtures import patch_join
from tests.fixtures.patch_join import example
from tests.reference.surfaces import read_report


class MixedBackend(unittest.TestCase):
    def test_seven_public_examples_and_every_frequency(self):
        # Printed feed impedances from the independent 1981 runs. Phased feeds
        # stay in declaration order. The final job is a three-point sweep.
        expected = {
            4: (54, [73.4811 + 22.4365j]),
            5: (96, [98.7383 + 3.50517j]),
            6: (24, [81.072 - 121.473j]),
            7: (6, [49.5218 + 25.3142j]),
            8: (20, [6.45153 + 113.212j, 42.4858 + 20.7082j]),
            9: (70, [25.7648 + 21.7456j]),
            10: (48, [24.7587 - 129.064j, 39.1155 + 16.7468j, 87.168 + 196.07j]),
        }
        for number, (count, impedances) in expected.items():
            with self.subTest(number=number):
                run = simulate(example(number))
                actual = [z for result in run.results for z in result.impedances]
                np.testing.assert_allclose(actual, impedances, rtol=5e-6, atol=1e-5)
                for result in run.results:
                    model = result.execution.model
                    self.assertEqual(model.unknowns, model.n + 2 * count)
                    xyz = result.solution.patch_currents
                    self.assertEqual(xyz.shape, (count, 3))
                    self.assertEqual(xyz.dtype, np.complex128)
                    self.assertFalse(xyz.flags.writeable)
                    normal = np.array([p.normal for p in model.patches])
                    np.testing.assert_allclose((xyz * normal).sum(1), 0, atol=1e-15)
                    (obs,) = result.observations
                    self.assertEqual(obs.values.shape, (370 if number == 7 else 703, 2))
                parsed = read_report(run.listing)
                self.assertEqual(
                    [len(t.rows) for t in parsed.tables if t.kind == "patch_current"],
                    [count] * len(run.results),
                )

    def test_units_direction_and_pattern(self):
        run = simulate(example(4))
        (result,) = run.results
        currents = result.solution.patch_currents
        first = result.execution.model.patches[0]
        for vector, magnitude, phase in (
            (first.t1, 0.0019418, 45.29),
            (first.t2, 0.0032184, 108.79),
        ):
            value = currents[0] @ vector
            self.assertAlmostEqual(abs(value), magnitude, delta=5.1e-8)
            self.assertAlmostEqual(np.angle(value, deg=True), phase, delta=0.0051)
        (obs,) = result.observations
        np.testing.assert_allclose(obs.points[351], (90, 180))
        self.assertAlmostEqual(abs(obs.values[351, 0]), 0.787614, delta=5.1e-7)
        self.assertAlmostEqual(np.angle(obs.values[351, 0], deg=True), -100.14, delta=0.0051)
        # Layout changes are a pure projection, independent of matrix storage.
        self.assertNotIn("CP TIME TAKEN", run.listing)
        self.assertIn("CP TIME TAKEN", run.render(layout="nec1981"))

    def test_contacts_or_gap_and_reversed_wire(self):
        for name, impedance in zip(
            patch_join.CASES,
            (294.378 + 468.588j, 294.378 + 468.588j, 287.427 + 476.703j, 38.0901 - 240.901j),
            strict=True,
        ):
            with self.subTest(name=name):
                run = simulate(patch_join.deck(name, True), dialect="fixed-bz")
                (result,) = run.results
                self.assertAlmostEqual(result.impedances[0], impedance, delta=0.001)
                model = result.execution.model
                contact = (7, 1, 2) if name == "down" else (1, -1, 2)
                self.assertEqual(model.patch_connections, () if name == "gap" else (contact,))
                segment = next(t for t in read_report(run.listing).tables if t.kind == "segment")
                row = segment.rows[contact[0] - 1]
                self.assertEqual(row[9 + contact[1]], 0 if name == "gap" else 10002)

    def test_tiling_on_join_and_perfect_ground(self):
        for text in (patch_join.deck("extra", True), example(7)):
            model = parse_program(text).executions[0].model
            with self.assertRaisesRegex(ValueError, "patches"):
                Plan(model)
            plan = Plan(replace(model, patches=()))
            g = plan.geometry()
            p = mixed.PatchGeometry.from_model(model.patches, g.wavelength, plan.alg)
            basis = plan.basis(g)
            wires = plan.assemble(g, basis)
            one = mixed.assemble(plan, g, basis, wires, p)
            tiled = mixed.assemble(plan, g, basis, wires, p, tile=3)
            torch.testing.assert_close(tiled, one)
            self.assertEqual(tiled.shape, (model.unknowns, model.unknowns))
            self.assertEqual(tiled.dtype, torch.complex128)
            with self.assertRaisesRegex(ValueError, "tile"):
                mixed.assemble(plan, g, basis, wires, p, tile=0)

    def test_restarted_drive_and_suppressed_wire_output(self):
        deck = example(4).split("RP ")[0]
        deck += "PT -1\nXQ\nEX 0 1 11 0 0 2\nXQ\nRP 0 2 1 0 10 30 20 0\nEN\n"
        with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as lu:
            run = simulate(deck)
        self.assertEqual(lu.call_count, 1)
        a, b, c = run.results
        self.assertIs(b.solution, c.solution)
        np.testing.assert_allclose(
            b.solution.patch_currents, 2j * a.solution.patch_currents, rtol=1e-10, atol=1e-15
        )
        self.assertEqual(run.listing.count("SURFACE PATCH CURRENTS"), 2)
        self.assertNotIn("CURRENTS AND LOCATION", run.listing)

    def test_reject_ambiguous_or_unimplemented_cases(self):
        joined = patch_join.deck("up", True).replace(b"XQ", b"EK\nXQ")
        with self.assertRaisesRegex(Unsupported, "EK at a patch contact"):
            parse_program(joined)
        enormous = example(4).replace("SM 3 3", "SM 20000 20000")
        with self.assertRaisesRegex(Unsupported, "patch count"):
            parse_program(enormous)
