"""Power and signed reflection controls on actual meridian solutions."""

import unittest

import torch

from antsolve import DefaultSolver
from antsolve.solvers import diagnostics as checks
from antsolve.solvers.axial import AirGap, CoaxialFeed, Jacket

MIRROR = [[0.8, 0, 0.6], [0.8, 0, -0.6]]


class AxialDiagnostics(unittest.TestCase):
    def test_centered_lossy_dipole(self):
        voltage = torch.tensor(1.5, dtype=torch.float64, requires_grad=True)
        result = DefaultSolver().solve_dipole(
            length=0.5,
            radius=0.001,
            feed=AirGap(0.002, 0.0005),
            frequency_hz=285e6,
            voltage=voltage,
            jacket=Jacket(0.0015, 2.3 - 0.05j),
        )
        balance = checks.power_balance(result, orders=(6, 12))
        self.assertGreater(balance.dissipated_w, 0)
        self.assertEqual(balance.ground_w, 0)
        self.assertLess(balance.residual_w.abs(), 1e-3 * balance.accepted_w)
        self.assertEqual(balance.component_change_w, balance.quadrature_change_w.abs())
        above, below = result.far_field(MIRROR)
        self.assertGreater(abs(above[0]), 0)
        self.assertLess(checks.symmetry(above[0], below[0], parity="odd").max_abs, 1e-14)
        self.assertLess(checks.symmetry(above[2], below[2], parity="even").max_abs, 1e-14)
        power = balance.radiated_w + balance.dissipated_w
        (slope,) = torch.autograd.grad(power, voltage)
        torch.testing.assert_close(slope, 2 * power / voltage, rtol=1e-10, atol=0)

    def test_disk_includes_the_lower_hemisphere(self):
        result = DefaultSolver().solve_monopole(
            height=0.125,
            radius=0.0005,
            feed=CoaxialFeed(0.000625, 0.002095, 2.1),
            screen_radius=0.1,
            frequency_hz=599.6e6,
        )
        balance = checks.power_balance(result)
        above, below = result.far_field(MIRROR)
        self.assertGreater(below.norm(), 0)
        self.assertGreater(checks.symmetry(above[2], below[2], parity="even").max_abs, 0.01)
        self.assertEqual(balance.dissipated_w, 0)
        self.assertEqual(balance.ground_w, 0)
        self.assertLess(balance.residual_w.abs(), 1e-3 * balance.accepted_w)
