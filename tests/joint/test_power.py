"""Power checks with prescribed currents, independent of the feed and global solve."""

from math import pi
import unittest

import torch

from necneo.solvers.joint import power
from necneo.solvers.joint.types import ETA, Currents
from .fixtures import tetrahedron, tile


def _sheet(current, z=0.0):
    shift = torch.as_tensor([0.0, 0.0, z], dtype=torch.float64)
    j = torch.tensor([current], dtype=torch.complex128)
    return Currents(tile(), shift, j)


class Radiation(unittest.TestCase):
    def test_dipole_limit(self):
        # A unit crossing current on this diagonal has moment (-1,1,0)/3 A m.
        k = 1e-4
        value = power.radiated((_sheet(1j),), k, order=3)
        expected = ETA * k**2 * (2 / 9) / (12 * pi)
        self.assertAlmostEqual(float(value / expected), 1.0, places=8)

    def test_interference_and_spacing_derivative(self):
        first = _sheet(1.0)
        second = _sheet(-1.0, z=0.1)
        single = power.radiated((first,), 1.0, order=8)
        combined = power.radiated((first, second), 1.0, order=8)
        self.assertGreater(float(combined), 0)
        self.assertLess(float(combined), 0.01 * float(single))

        def watts(shift):
            moved = Currents(second.surface, shift, second.j)
            return power.radiated((first, moved), 1.0, order=8)

        shift = second.shift.requires_grad_()
        slope = torch.autograd.grad(watts(shift), shift)[0]
        step = torch.tensor([0, 0, 1e-5], dtype=torch.float64)
        delta = (watts(shift.detach() + step) - watts(shift.detach() - step)) / (2 * step[2])
        self.assertGreater(float(delta), 0)
        torch.testing.assert_close(slope[2], delta, rtol=1e-7, atol=1e-12)

    def test_extinction_uses_conjugates_and_keeps_signed_residual(self):
        j = torch.arange(6, dtype=torch.float64).to(torch.complex128)
        body = Currents(tetrahedron(), torch.zeros(3, dtype=torch.float64), 1j * j, -j)
        incident = torch.cat((body.j, body.m))
        k = 0.5
        scattered = power.radiated((body,), k, order=8)
        for sign in (-1, 1):
            absorbed = power.absorbed((body,), k, incident=sign * incident, order=8)
            self.assertAlmostEqual(float(absorbed + scattered), sign * 55)
        self.assertEqual(float(power.absorbed((_sheet(1),), k)), 0)
        with self.assertRaisesRegex(ValueError, "incident"):
            power.absorbed((body,), k)
        with self.assertRaisesRegex(ValueError, "one dielectric"):
            power.absorbed((body, body), k, incident=incident)

    def test_orders(self):
        for order in [True, 1, 1.5, 10**10]:
            with self.assertRaisesRegex(ValueError, "order"):
                power.radiated((_sheet(1),), 1.0, order=order)
