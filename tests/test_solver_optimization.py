"""Tune length on one mesh. Only then change the mesh at the same length."""

import unittest

import torch

from tests.fixtures.antennas import dipole
from antsolve import NEC2, Galerkin
from antsolve.design import mesh_for
from antsolve.design.diagnostics import mesh_change


def tune(solver, mesh):
    """Newton steps on reactance at a fixed frequency and fixed feed width."""
    length = torch.tensor(0.50, dtype=torch.float64)
    for _ in range(6):
        length.requires_grad_()
        station = solver.solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
        x = station.impedance_ohm.imag
        if abs(x.item()) < 1e-7:
            return length.detach(), station
        (slope,) = torch.autograd.grad(x, length)
        length = (length - x / slope).detach()
    raise ArithmeticError("dipole reactance did not converge")


class GeometryTuning(unittest.TestCase):
    def test_one_gradient_step_improves_the_match_on_the_same_mesh(self):
        mesh = mesh_for(*dipole(), counts={"lower": (10,), "upper": (10,)})
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):
                length = torch.tensor(0.50, dtype=torch.float64, requires_grad=True)

                def reflected_power(x):
                    station = solver.solve(*dipole(x), mesh=mesh, frequency_hz=299_792_458)
                    self.assertEqual(station.solver, solver.name)
                    self.assertIs(station.mesh, mesh)
                    z = station.impedance_ohm
                    return ((z - 50) / (z + 50)).abs().square()

                initial = reflected_power(length)
                (slope,) = torch.autograd.grad(initial, length)
                self.assertTrue(torch.isfinite(slope))
                # A fixed 5 mm change in the direction of decreasing reflected power.
                after = reflected_power(length.detach() - 0.005 * slope.sign())
                self.assertLess(after.item(), initial.item())

    def test_tuning_is_separate_from_checking_the_mesh(self):
        mesh = mesh_for(*dipole(), counts={"lower": (10,), "upper": (10,)})
        finer = mesh.subdivide(wire_factor=2, drive_factor=2)
        for solver, target, shift in (
            (NEC2(), 0.4744365, 1.1571),
            (Galerkin(), 0.4738122, 0.0084),
        ):
            with self.subTest(solver=solver.name):
                length, tuned = tune(solver, mesh)
                self.assertIs(tuned.mesh, mesh)
                self.assertAlmostEqual(length.item(), target, delta=1e-6)
                self.assertLess(abs(tuned.impedance_ohm.imag.item()), 1e-7)
                with torch.inference_mode():
                    checked = solver.solve(*dipole(length), mesh=finer, frequency_hz=299_792_458)
                    difference = mesh_change(tuned, checked, azimuth_deg=0, elevation_deg=0)
                self.assertEqual(difference.solver, solver.name)
                self.assertAlmostEqual(
                    difference.delta_impedance_ohm.imag.item(), shift, delta=0.001
                )
                self.assertTrue(torch.isfinite(difference.delta_gain).all())
