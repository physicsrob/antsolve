"""Physical port and radiation checks for a coax-fed monopole."""

import unittest

from necneo import Modern
from necneo.solvers.axial import CoaxialFeed


VACUUM = dict(
    height=0.03125,
    radius=0.00117,
    frequency_hz=2.133e9,
    feed=CoaxialFeed(pin_radius=0.00117, wall_radius=0.0022),
)


class Monopole(unittest.TestCase):
    def test_vacuum_against_independent_integral_equation(self):
        # experiments/lab/coax/independent.csv, vacuum, n=24. Convert
        # equivalent dipole mS to physical monopole mS.
        result = Modern().solve_monopole(**VACUUM)
        reference = 2 * (14.41415942 + 2.23199619j)
        self.assertLess(abs(1000 / result.impedance.item() - reference), 0.002)
        self.assertLess(abs(result.radiated_power() / result.accepted_power - 1), 1e-3)
