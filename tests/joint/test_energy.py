"""Per-solid real work and interference in assemblies."""

import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, cube, power, surface
from antsolve.solvers.joint.types import Currents
from .fixtures import tetrahedron, tile


class Prescribed(unittest.TestCase):
    def setUp(self):
        shift = torch.tensor([0.0, 0.0, 1.5], dtype=torch.float64)
        j = torch.arange(1, 7, dtype=torch.float64).to(torch.complex128)
        self.metal = Currents(tile(), torch.zeros_like(shift), j[:1])
        self.a = Currents(tetrahedron(), shift, 1j * j, j)
        self.b = Currents(tetrahedron(), -shift, j, -1j * j)
        self.e_h = torch.cat((1j * j, j))

    def test_no_dielectric_and_legacy_one_dielectric(self):
        empty = power.absorbed_powers((self.metal,), 1.0)
        self.assertEqual(empty.shape, (0,))
        self.assertEqual(empty.dtype, torch.float64)
        self.assertEqual(empty.device.type, "cpu")
        self.assertEqual(power.absorbed((self.metal,), 1.0).item(), 0.0)
        bare = power.absorbed_powers((), 1.0)
        self.assertEqual((bare.shape, bare.dtype, bare.device.type), ((0,), torch.float64, "cpu"))
        self.assertFalse(bare.requires_grad)
        # Only the later metal carries a live current.
        j = self.metal.j.clone().requires_grad_()
        metals = self.metal, Currents(tile(), self.metal.shift, j)
        live = power.absorbed_powers(metals, 1.0)
        self.assertEqual((live.shape, live.dtype, live.device.type), ((0,), torch.float64, "cpu"))
        (slope,) = torch.autograd.grad(power.absorbed(metals, 1.0), j)
        self.assertEqual(slope.dtype, torch.complex128)
        self.assertEqual(slope.abs().max().item(), 0.0)
        currents = self.metal, self.a
        single = power.absorbed(currents, 1.0, order=4, incident=self.e_h)
        vector = power.absorbed_powers(currents, 1.0, order=4, incident=(self.e_h,))
        torch.testing.assert_close(vector, single.reshape(1))

    def test_local_extinction_and_signed_sum(self):
        bodies = self.a, self.b
        incident = self.e_h, 2j * self.e_h
        # uB = -j uA, ||uA||² / 2 = 91. Both J and M do real work.
        expected = torch.tensor([91.0, -182.0], dtype=torch.float64)
        expected -= torch.stack([power.radiated((b,), 1.0, order=6) for b in bodies])
        for solids, illumination, target in (
            (bodies, incident, expected),
            (bodies[::-1], incident[::-1], expected.flip(0)),
        ):
            currents = (self.metal, *solids)
            kwargs = dict(order=6, incident=illumination)
            watts = power.absorbed_powers(currents, 1.0, **kwargs)
            torch.testing.assert_close(watts, target)
            torch.testing.assert_close(power.absorbed(currents, 1.0, **kwargs), watts.sum())

    def test_reject_ambiguous_or_malformed_incident_vectors(self):
        for bad in ((), (self.e_h,), self.e_h, (self.e_h, self.e_h, self.e_h)):
            with self.assertRaisesRegex(ValueError, "incident"):
                power.absorbed_powers((self.a, self.b), 1.0, incident=bad)
        for bad in (None, self.e_h.real, self.e_h[:, None], self.e_h * float("nan")):
            with self.assertRaisesRegex(ValueError, "incident"):
                power.absorbed_powers((self.a,), 1.0, incident=(bad,))
        with self.assertRaisesRegex(ValueError, "metal"):
            power.absorbed_powers((self.a, self.metal), 1.0, incident=(self.e_h,))


class TwoSolids(unittest.TestCase):
    centers = ((-0.26, 0.04, 0.10), (0.29, -0.06, 0.02))
    epsilon = (2 - 0.2j, 3 - 0.1j)

    @classmethod
    def setUpClass(cls):
        square = tile()
        points = (square.points - [0.5, 0.5, 0]) * 0.28 + [0.08, -0.06, -0.44]
        cls.port = Port(surface(points, square.triangles), np.array([[2.0, -1.0, 0.0]] * 2))
        cls.solids = cube(cls.centers[0], 0.22, 1), cube(cls.centers[1], 0.24, 1)
        cls.options = dict(frequency_hz=55e6, order=8, mutual_order=8)
        cls.system = DefaultSolver().prepare_surfaces(cls.port, solids=cls.solids, **cls.options)

    def test_conservation_and_solid_order(self):
        tx = self.system.solve(epsilon_r=self.epsilon)
        heat = tx.absorbed_powers(order=8)
        self.assertTrue((heat > 0).all())
        torch.testing.assert_close(heat.sum(), tx.absorbed_power(order=8), rtol=1e-12, atol=0)
        torch.testing.assert_close(
            tx.radiated_power(order=8) + heat.sum(), tx.accepted_power, rtol=1e-7, atol=0
        )
        exchanged = DefaultSolver().solve_surfaces(
            self.port, solids=self.solids[::-1], epsilon_r=self.epsilon[::-1], **self.options
        )
        torch.testing.assert_close(
            exchanged.absorbed_powers(order=8), heat.flip(0), rtol=1e-8, atol=0
        )
        self.assertEqual(self.system.without_solid().solve().absorbed_powers().numel(), 0)

    def test_each_receiving_body_with_external_illumination(self):
        wave = ((2 / 3, -1 / 3, 2 / 3), (1 + 2j, 2 + 4j, 0))
        rx = self.system.solve(epsilon_r=self.epsilon, voltage=0, incident=wave)
        heat = rx.absorbed_powers(order=8)
        for watts, center in zip(heat, self.centers, strict=True):
            self.assertGreater(watts.item(), 0)
            inward = rx.inward_flux(center, 0.21, order=14)
            torch.testing.assert_close(inward, watts, rtol=1e-5, atol=0)

    def test_transparent_interface_keeps_its_residual(self):
        # In air, the fictitious interior and the exterior use the same
        # impedance and wavelength. Any leakage appears on both sides.
        air = self.system.solve(epsilon_r=(self.epsilon[0], 1.0))
        residual = air.absorbed_powers(order=8)[1]
        leakage = power.radiated((air.currents[-1],), air.k, order=8)
        self.assertGreater(leakage.item(), 0)
        torch.testing.assert_close(residual, leakage, rtol=1e-5, atol=0)

    def test_position_permittivity_and_loss_for_each_solid(self):
        def heat_nw(x):
            shifts = [(0, 0, 0), (x[0], 0, 0), (x[1], 0, 0)]
            epsilon = torch.complex(x[2:4], -x[4:6])
            result = self.system.solve(epsilon_r=epsilon, shifts=shifts)
            return 1e9 * result.absorbed_powers(order=8)

        x = torch.tensor([0, 0, 2.0, 3.0, 0.2, 0.1], dtype=torch.float64)
        jac = torch.func.jacrev(heat_nw)(x)
        torch.testing.assert_close(jac, torch.func.jacfwd(heat_nw)(x), rtol=1e-8, atol=1e-10)
        # Check all twelve slopes, including the effect on the other body.
        h = 1e-5
        for expected, step in zip(jac.T, h * torch.eye(6, dtype=x.dtype), strict=True):
            centered = (heat_nw(x + step) - heat_nw(x - step)) / (2 * h)
            torch.testing.assert_close(expected, centered, rtol=2e-5, atol=1e-8)
