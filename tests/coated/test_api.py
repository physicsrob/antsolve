"""Exercise the public interface, including the solution diagnostics."""

import unittest

import torch

from antsolve import DefaultSolver, NEC2
from antsolve.solvers.coated import LineSection, RoundConductor
from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement


class LineInterface(unittest.TestCase):
    def test_close_pair(self):
        d = torch.tensor(0.0024, dtype=torch.float64, requires_grad=True)
        left = RoundConductor(0.0005, outer_radius=0.001, epsilon_r=2.3 - 0.04j)
        right = RoundConductor(0.0008, outer_radius=0.0013, epsilon_r=4 - 0.16j)
        args = dict(spacing=d, frequency_hz=10e6)
        self.assertFalse(hasattr(NEC2(), "line_parameters"))
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            DefaultSolver(max_matrix_bytes=32767).line_parameters(left, right, order=32, **args)
        readings = []
        for order in (64, 96, 128):
            line = DefaultSolver().line_parameters(left, right, order=order, **args)
            self.assertIsInstance(line, LineSection)
            readings.append(
                RefinementSample(
                    order,
                    setup="10 MHz separated jackets",
                    values={"Z0": line.characteristic_impedance, "loss": line.jacket_heat(2).sum()},
                )
            )
        report = check_refinement(
            readings, tolerances={"Z0": Tolerance(absolute=1e-6), "loss": Tolerance(relative=1e-7)}
        )
        self.assertTrue(report.met, report)
        self.assertAlmostEqual(line.characteristic_impedance.real.item(), 112.949, places=3)
        self.assertAlmostEqual(line.characteristic_impedance.imag.item(), 0.670, places=3)
        (slope,) = torch.autograd.grad(line.characteristic_impedance.real, d)
        self.assertGreater(slope.item(), 0)
