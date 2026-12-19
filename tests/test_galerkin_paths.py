"""The analytical-edge method through both public APIs and saved systems."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from necneo import NEC2, Galerkin
from necneo.design import Point, Soil, Voltage, mesh_for, wire
from necneo.solvers.integrals import assembly
from tests.test_green_jobs import DIPOLE, FEED, READ, SAVE
from tests.test_solver_projection import _dipole


class IntegrationMode(unittest.TestCase):
    def setUp(self):
        self.solver = Galerkin(integration="edges")

    def test_selection_and_factor_identity(self):
        self.assertEqual(Galerkin().name, "galerkin")
        self.assertEqual(Galerkin().integration, "field")
        self.assertEqual(self.solver.name, "galerkin_edges")
        self.assertEqual(NEC2().name, "nec2")
        with self.assertRaisesRegex(ValueError, "integration"):
            Galerkin(integration="edge")
        run = self.solver.simulate(SAVE)
        self.assertEqual(run.solver, self.solver.name)
        data = run.artifacts["NGF2D.NEC"]
        saved = self.solver.read_green(data)
        self.assertEqual(saved.solver, self.solver.name)
        for other in (NEC2(), Galerkin()):
            with self.subTest(other=other.name):
                with self.assertRaisesRegex(ValueError, "cannot import"):
                    other.read_green(data)
                with self.assertRaisesRegex(ValueError, "cannot import"):
                    other.simulate(READ, green=saved)
                with self.assertRaisesRegex(ValueError, "cannot import"):
                    self.solver.read_green(other.simulate(SAVE).saves[0].file.to_bytes())
        with self.assertRaisesRegex(ValueError, "decoded_factors"):
            replace(saved, solver="galerkin")
        direct = self.solver.simulate(DIPOLE + FEED + "EN\n")
        with patch.object(assembly, "wire_map", side_effect=AssertionError("unexpected assembly")):
            replay = self.solver.simulate(READ, green=saved)
        np.testing.assert_allclose(
            replay.results[0].impedances, direct.results[0].impedances, rtol=1e-13
        )

    def test_loaded_continuation_reuses_the_right_operator(self):
        prefix = DIPOLE.replace("GE\n", "GE 1\n")
        controls = "GN 0 0 0 0 13 .005\nEK\nKH 0 0 0 0 .22\n"
        prefix = prefix.replace("0 0 -.25 0 0 .25", "0 0 .05 0 0 .55")
        extra = "GW 2 7 .2 0 .05 .2 0 .55 .0015\n"
        body = "LD 0 2 1 7 12\n" + FEED + "EN\n"
        original = prefix + controls + "WG\nEN\n"
        fresh = prefix.replace("GE 1", extra + "GE 1") + controls + body
        restart = "CE\nGF\n" + extra + "GE 1\n" + body
        for parts in (1, 2):
            with self.subTest(parts=parts):

                def run(text, **kwargs):
                    return self.solver.simulate(text, subdivisions=parts, **kwargs)

                saved = run(original).saves[0].file
                after = run(restart, green=saved).results[0]
                before = run(fresh).results[0]
                np.testing.assert_allclose(
                    after.solution.currents, before.solution.currents, rtol=1e-9
                )
                np.testing.assert_allclose(after.impedances, before.impedances, rtol=1e-10)

    def test_ports_and_slopes_against_independent_wire_integrals(self):
        from experiments.integration.line_systems import ports

        rows = list(ports(installed=True))
        self.assertEqual(len({row[0] for row in rows}), 17)
        self.assertEqual(len(rows), 27)
        for case, method, z_error, variable, unit, _, slope_error in rows:
            with self.subTest(case=case, variable=variable, unit=unit):
                self.assertEqual(method, self.solver.name)
                self.assertLess(z_error, 1e-7)
                self.assertLess(slope_error, 1e-6)

    def test_physical_design_over_soil(self):
        mesh = mesh_for(*_dipole(0.5), counts={"left": (5,), "right": (5,)})

        def impedance(x, solver=self.solver):
            length, height, mhz = x
            # Move the physical antenna and its drive together.
            a, b = Point(0, -0.01, height), Point(0, 0.01, height)
            body = {
                "left": wire(Point(0, -length / 2, height), a, radius=0.001),
                "right": wire(b, Point(0, length / 2, height), radius=0.001),
            }
            response = solver.solve(
                body, Voltage(a, b), frequency_hz=mhz * 1e6, ground=Soil(13, 0.005), mesh=mesh
            )
            self.assertEqual(response.solver, solver.name)
            return response.impedance_ohm

        x = torch.tensor([0.5, 0.16, 299.8], dtype=torch.float64, requires_grad=True)
        first, old = impedance(x), impedance(x, Galerkin())
        torch.testing.assert_close(first, old, rtol=1e-9, atol=1e-9)
        self.assertTrue(torch.autograd.gradcheck(impedance, x, eps=1e-5, atol=3e-6, rtol=1e-5))


class Curvature(unittest.TestCase):
    def test_tilt_at_and_near_exact_parallelism(self):
        from experiments.integration.models import tilted_pair

        solver = Galerkin(integration="edges")

        def reactance(x):
            return tilted_pair(solver, x).imag

        def grad(x):
            return torch.autograd.grad(reactance(x), x)[0]

        def tangent(x):
            return torch.func.jvp(reactance, (x,), (torch.ones_like(x),))[1]

        for angle in (0.0, 0.5):
            with self.subTest(milliradians=angle):
                x = torch.tensor(angle, dtype=torch.float64, requires_grad=True)
                step = 1e-4
                expected = (grad(x + step) - grad(x - step)) / (2 * step)
                reverse = torch.autograd.functional.hessian(reactance, x)
                mixed = torch.func.hessian(reactance)(x)
                forward = torch.func.jvp(tangent, (x.detach(),), (torch.ones_like(x),))[1]
                torch.testing.assert_close(reverse, expected, rtol=1e-6, atol=1e-7)
                torch.testing.assert_close(reverse, mixed, rtol=1e-8, atol=1e-9)
                torch.testing.assert_close(reverse, forward, rtol=1e-8, atol=1e-9)

    def test_bent_feedline_including_cross_derivatives(self):
        from experiments.integration.models import DOUBLETS

        model = DOUBLETS["routed"]
        solver = Galerkin(integration="edges")

        def reactance(x):
            return model.impedance(solver, x).imag

        def gradient(x):
            return torch.autograd.grad(reactance(x), x)[0]

        x = model.start().requires_grad_()
        steps = x * 1e-5
        columns = [
            (gradient(x + d) - gradient(x - d)) / (2 * h)
            for d, h in zip(steps.diag(), steps, strict=True)
        ]
        measured = torch.func.hessian(reactance)(x)
        torch.testing.assert_close(measured, torch.stack(columns, 1), atol=1e-8, rtol=1e-6)
        torch.testing.assert_close(measured, measured.T, atol=1e-9, rtol=1e-8)
