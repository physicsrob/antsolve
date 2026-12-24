"""Ground choice is independent of wire solver, physical geometry and mesh search."""

import unittest

import numpy as np
import torch

from antsolve import NEC2, DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, optimize_mesh, solve, wire
from antsolve.design.diagnostics import mesh_change
from tests.fixtures.loads import SOIL, F, dipole_mesh, loaded_deck, loaded_dipole


def layout(height):
    a, b = Point(-0.01, 0, height), Point(0.01, 0, height)
    return {
        "left": wire(Point(-0.25, 0, height), a, radius=0.001),
        "right": wire(b, Point(0.25, 0, height), radius=0.001),
    }, Voltage(a, b)


class SoilModel(unittest.TestCase):
    def test_loaded_design_sweep_uses_the_table_of_each_deck(self):
        wires, drive, loads = loaded_dipole()
        opts = dict(ground=SOIL, loads=loads, mesh=dipole_mesh(wires, drive))
        for solver in (DefaultSolver(), NEC2()):
            result = solver.solve(
                wires, drive, frequency_hz=[F, 2 * F], ground_model="sommerfeld", **opts
            )
            self.assertEqual(result.ground_model, "sommerfeld")
            self.assertEqual(result.ground, SOIL)
            for i, f in enumerate((7.15, 14.3)):
                text = loaded_deck(SOIL).replace("GN 0", "GN 2").replace("7.15", str(f))
                ref = solver.simulate(text).results[0]
                np.testing.assert_allclose(result.impedance_ohm[i], ref.impedances[0], rtol=2e-8)
                np.testing.assert_allclose(result.load_loss_w[i], ref.solution.loss, rtol=2e-8)
                grid = ref.observations[0]
                t, p = result.far_field(
                    azimuth_deg=grid.points[:, 1], elevation_deg=90 - grid.points[:, 0]
                )
                np.testing.assert_allclose(
                    np.column_stack((t[i], p[i])), grid.values, rtol=2e-8, atol=1e-10
                )

    def test_mesh_selection_and_height_derivative(self):
        hz = 299.8e6
        args = layout(0.5)
        mesh = mesh_for(*args, max_length_m=0.06)
        options = dict(ground=SOIL, frequency_hz=hz)
        study = optimize_mesh(
            *args, mesh=mesh, ground_model="sommerfeld", stability=0.10, max_solves=4, **options
        )
        self.assertTrue(study.met)

        def design(h):
            return solve(*layout(h), mesh=mesh, ground_model="sommerfeld", **options)

        h = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
        z = design(h).impedance_ohm
        self.assertAlmostEqual(z.item(), study.trials[0].samples[0].impedance_ohm, delta=1e-8)
        dvdh = torch.autograd.grad(z.real, h)[0]

        def value(t):
            return design(t).impedance_ohm.real

        _, fwd = torch.func.jvp(value, (h.detach(),), (torch.ones_like(h),))
        diff = (value(0.500001) - value(0.499999)) / 2e-6
        torch.testing.assert_close(dvdh, diff, rtol=2e-6, atol=1e-6)
        torch.testing.assert_close(dvdh, fwd, rtol=2e-8, atol=1e-6)
        default = solve(*args, mesh=mesh, **options)
        self.assertEqual(default.ground_model, "reflection")
        with self.assertRaisesRegex(ValueError, "ground"):
            mesh_change(default, design(0.5), azimuth_deg=45, elevation_deg=30)

    def test_frequencies_and_invalid_models(self):
        args = layout(0.5)
        h = torch.tensor(299.8e6, dtype=torch.float64, requires_grad=True)
        for options in (dict(ground_model="sommerfeld"), dict(ground=SOIL, ground_model="unknown")):
            with self.assertRaisesRegex(ValueError, "ground_model"):
                solve(*args, frequency_hz=h, **options)

        def voltage(f):
            return solve(
                *args, ground=SOIL, ground_model="sommerfeld", frequency_hz=f
            ).impedance_ohm.real

        with self.assertRaisesRegex(ValueError, "fixed frequencies"):
            voltage(h)
        with self.assertRaisesRegex(ValueError, "fixed frequencies"):
            torch.func.jvp(voltage, (h.detach(),), (torch.ones_like(h),))
        for solver in (NEC2(), DefaultSolver()):
            s = solver.solve(*args, ground=SOIL, frequency_hz=h, ground_model="reflection")
            self.assertEqual(s.ground_model, "reflection")
            self.assertTrue(torch.isfinite(torch.autograd.grad(s.impedance_ohm.real, h)[0]))
