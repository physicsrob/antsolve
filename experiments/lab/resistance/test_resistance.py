"""Fresh low-cost checks of the numerical boundary and material models."""

from math import pi
import unittest

from .antenna import Antenna, METAL
from .materials import clad, copper, debye, planar


class Conductor(unittest.TestCase):
    def test_passive_steel(self):
        for f in (531e6, 752e6):
            for mu in (1, 10 - 10j, 500):
                z, bound = clad(f, mu=mu)
                self.assertLess(abs(z / copper(f) - 1), bound)
                self.assertLess(bound, 2e-5)
            self.assertLess(abs(copper(f) / planar(f) - 1), 0.004)

    def test_material_limits(self):
        self.assertEqual(debye(0), 2.3)
        eps = debye(1e9)
        self.assertAlmostEqual(-eps.imag / eps.real, 0.0002, places=14)

    def test_current_reaction(self):
        rod = Antenna(True)
        x = 0.422578
        f = x * 299.8e6 / 0.2032
        z, cap = copper(f), planar(f)
        ideal = rod.solve(x, sample=True)
        first = (ideal.length * z + ideal.tip_length * cap) / (2 * pi * METAL)
        h = 0.03
        one = rod.solve(x, surface=h * z, cap=h * cap)
        two = rod.solve(x, surface=2 * h * z, cap=2 * h * cap)
        derivative = (4 / one.y - 3 / ideal.y - 1 / two.y) / (2 * h)
        self.assertLess(abs(derivative / first - 1), 1e-5)
        self.assertGreater(two.barrel, one.barrel)
        self.assertGreater(one.ends, 0)
        self.assertLess(abs(two.residual), 0.001)
