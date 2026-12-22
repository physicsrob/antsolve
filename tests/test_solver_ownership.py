"""Frequency ownership and zero loss on differentiable wire systems."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import torch

from experiments.design.antennas import dipole
from antsolve import NEC2, Galerkin
from antsolve.design import mesh_for
from antsolve.design.physical import SeriesLoad
from antsolve.kernels import Plan
from antsolve.solvers.problem import Sampling, Wires


class BoundMeasurements(unittest.TestCase):
    def test_sampling_limit_applies_before_batched_or_single_preparation(self):
        wires, drive = dipole()
        wires = {name: replace(wire, radius=1e-6) for name, wire in wires.items()}
        mesh = mesh_for(wires, drive, counts={"lower": (2048,), "upper": (2048,)})
        self.assertEqual(mesh.segment_count, 4097)
        for solver in (NEC2(), Galerkin()):
            for options in (
                {},
                {"loads": (SeriesLoad(drive.minus, drive.plus),)},
                {"subdivisions": (1,) * mesh.segment_count},
            ):
                with (
                    self.subTest(solver=solver.name, options=tuple(options)),
                    patch.object(Plan, "solve", side_effect=AssertionError("allocated a matrix")),
                    patch.object(type(solver), "prepare", side_effect=AssertionError("prepared")),
                    self.assertRaisesRegex(ValueError, "4096"),
                ):
                    solver.solve(wires, drive, mesh=mesh, frequency_hz=299.8e6, **options)

    def test_reused_preparation_owns_the_frequency_used_for_charge(self):
        points = torch.tensor([[0, 0, -0.25], [0, 0, 0.25]], dtype=torch.float64)
        wires = Wires(tuple(points), ((0, 1),), (points.new_tensor(0.001),))
        sampling = Sampling.from_counts((11,), 1)
        drive = (sampling.voltage_on_segment(6, 1.0),)
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):
                hz = points.new_tensor(299_792_458.0, requires_grad=True)
                system = solver.prepare(wires, sampling, hz)
                first = system.excite(drive)
                with torch.no_grad():
                    hz.mul_(2)
                second = system.excite(drive)
                torch.testing.assert_close(first.segment_currents_a, second.segment_currents_a)
                charge = second.line_charge_c_per_m
                self.assertGreater(charge.abs().max().item(), 1e-12)
                torch.testing.assert_close(first.line_charge_c_per_m, charge, rtol=0, atol=0)
                # Owning the frequency must preserve its connection to the optimizer.
                (slope,) = torch.autograd.grad(charge.real[0], hz)
                self.assertTrue(torch.isfinite(slope))
                self.assertGreater(abs(slope.item()), 0)

    def test_unloaded_loss_keeps_zero_geometry_and_frequency_derivatives(self):
        mesh = mesh_for(*dipole(), counts={"lower": (5,), "upper": (5,)})
        for solver in (NEC2(), Galerkin()):
            for parts, frequency in ((1, 299_792_458.0), (2, [299_792_458.0, 301e6])):
                with self.subTest(solver=solver.name, parts=parts):
                    length = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
                    hz = torch.tensor(frequency, dtype=torch.float64, requires_grad=True)
                    result = solver.solve(
                        *dipole(length), mesh=mesh, frequency_hz=hz, subdivisions=parts
                    )
                    loss = result.load_loss_w
                    torch.testing.assert_close(loss, torch.zeros_like(hz))
                    dl, df = torch.autograd.grad(loss.sum(), (length, hz))
                    torch.testing.assert_close(dl, torch.zeros_like(length))
                    torch.testing.assert_close(df, torch.zeros_like(hz))
