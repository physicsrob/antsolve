"""Offline controls for plane-wave excitation and the resulting currents."""

from dataclasses import FrozenInstanceError, replace
import math
import unittest

import torch

from antsolve import parse_program
from antsolve.kernels import Geometry, NEC2, Plan, mixed
from antsolve.kernels.incident import PlaneWave, plane_rhs
from tests.test_mixed_combinations_reference import deck


def axes():
    # Three orthogonal wire tests and one xy face at the phase origin.
    xyz = torch.eye(3, dtype=torch.float64)
    center = torch.zeros_like(xyz)
    sizes = xyz[0] * 0 + 0.01
    g = Geometry(center, xyz, sizes, sizes * 0.001, xyz[0, 0])
    t = xyz[None, :2]
    patch = mixed.PatchGeometry(center[:1], t, sizes[:1], -t.flip(1))
    return g, patch


class IncidentTests(unittest.TestCase):
    def test_types_and_polarization(self):
        g, p = axes()
        for kind, sign in ((1, 0), (2, -1), (3, 1)):
            with self.subTest(kind=kind):
                wave = PlaneWave(kind, 0, 0, 0, 0.5)
                rhs = plane_rhs(wave, g, p, -1, None)
                h = 2.654420938e-3
                expected = torch.tensor(
                    [-1, 0.5j * sign, 0, -h, -0.5j * sign * h], dtype=torch.complex128
                )
                torch.testing.assert_close(rhs, expected, atol=1e-15, rtol=0)
                torch.testing.assert_close(plane_rhs(wave, g, None, -1, None), rhs[:3])
                empty = replace(
                    g,
                    center=g.center[:0],
                    direction=g.direction[:0],
                    length=g.length[:0],
                    radius=g.radius[:0],
                )
                torch.testing.assert_close(plane_rhs(wave, empty, p, -1, None), rhs[3:])
                reverse = replace(p, tests=-p.tests)
                torch.testing.assert_close(plane_rhs(wave, empty, reverse, -1, None), -rhs[3:])

    def test_phase_and_perfect_image(self):
        g, p = axes()
        wave = PlaneWave(1, 0, 0, 0, 0)
        raised = replace(g, center=g.center + g.direction[2] / 4)
        value = plane_rhs(wave, raised, None, -1, None)
        self.assertAlmostEqual(value[0].item(), -1j, delta=3e-10)
        direct = plane_rhs(wave, g, p, -1, None)
        total = plane_rhs(wave, g, p, 1, None)
        self.assertEqual(torch.count_nonzero(total[:3]), 0)
        torch.testing.assert_close(total[3:], 2 * direct[3:])
        self.assertEqual(NEC2.incident_admittance, 2.654420938e-3)

    def test_finite_ground_and_gradient(self):
        g, p = axes()
        wave = PlaneWave(3, 37, 41, 19, 0.7)
        eps = (7, -3)
        sigma = (7, 3 / NEC2.soil_loss)
        expected = plane_rhs(wave, g, p, 0, eps)
        torch.testing.assert_close(plane_rhs(wave, g, p, 2, sigma), expected, atol=1e-14, rtol=0)

        def excitation(wires, face, wavelength):
            geom = replace(g, center=wires, wavelength=wavelength)
            return plane_rhs(wave, geom, replace(p, center=face), 0, sigma)

        arguments = tuple(x.clone().requires_grad_() for x in (g.center, p.center, g.wavelength))
        self.assertTrue(torch.autograd.gradcheck(excitation, arguments))

    def test_mixed_rhs_and_current_against_native_samples(self):
        # Same geometry and plane wave as soil_ex2 in the optional trace.
        model = parse_program(deck("soil")).executions[0].model
        plan = Plan(replace(model, patches=(), sources=()))
        g = plan.geometry()
        p = mixed.PatchGeometry.from_model(model.patches, g.wavelength, plan.alg)
        rhs = plane_rhs(PlaneWave(2, 32, 70, 17, 0.45), g, p, model.ground, model.soil)
        expected = [
            0.47445195701095866 - 0.01855041492697096j,
            -0.35254543703973373 + 0.13553297001799763j,
            -0.0011395187811685968 + 0.0011932714043520207j,
            0.00024010159269629043 + 0.0010321849402243877j,
        ]
        torch.testing.assert_close(
            rhs[[0, 9, 14, 25]], rhs.new_tensor(expected), atol=1e-14, rtol=0
        )
        basis = plan.basis(g)
        matrix = mixed.assemble(plan, g, basis, plan.assemble(g, basis), p)
        x = torch.linalg.solve(matrix, rhs)
        a, _, c = plan.currents(g, basis, x[: plan.n])
        current = torch.cat((a + c, p.currents(x[plan.n :]).flatten()))
        expected = [
            0.0003710502633415486 - 0.00019259166974452046j,
            0.0016005241071684172 - 0.00034421193549895356j,
            -0.001187727381518959 + 0.0005893038334437463j,
            0.0005415811528967153 + 0.0008189357350633496j,
        ]
        torch.testing.assert_close(
            current[[0, 3, 14, 31]], current.new_tensor(expected), atol=1e-12, rtol=1e-9
        )

    def test_frozen_description_and_invalid_inputs(self):
        wave = PlaneWave(1, 0, 0, 0, 0)
        with self.assertRaises(FrozenInstanceError):
            wave.eta = 1
        with self.assertRaisesRegex(ValueError, "EX"):
            replace(wave, kind=4)
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            replace(wave, theta=math.nan)
        with self.assertRaisesRegex(ValueError, "ground"):
            plane_rhs(wave, *axes(), 9, None)
