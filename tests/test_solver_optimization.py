"""Tune length on one mesh. Only then change the mesh at the same length."""

import unittest

import torch

from experiments.design.antennas import dipole
from experiments.solvers import NEC2, Galerkin
from necneo.design import mesh_for
from necneo.design.diagnostics import mesh_change


def tune(solver, mesh):
    """Newton steps on reactance at a fixed frequency and fixed feed width."""
    length = torch.tensor(0.50, dtype=torch.float64)
    for step in range(6):
        length.requires_grad_()
        station = solver.solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
        x = station.impedance_ohm.imag
        if abs(x.item()) < 1e-7:
            return length.detach(), station, step
        (slope,) = torch.autograd.grad(x, length)
        length = (length - x / slope).detach()
    raise ArithmeticError("dipole reactance did not converge")


class GeometryTuning(unittest.TestCase):
    def test_tuning_is_separate_from_checking_the_mesh(self):
        mesh = mesh_for(*dipole(), counts={"lower": (10,), "upper": (10,)})
        finer = mesh.subdivide(wire_factor=2, drive_factor=2)
        for solver, target, shift in (
            (NEC2(), 0.4744365, 1.1571),
            (Galerkin(), 0.4740052, 0.7334),
        ):
            with self.subTest(solver=solver.name):
                length, tuned, steps = tune(solver, mesh)
                self.assertEqual(steps, 3)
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
