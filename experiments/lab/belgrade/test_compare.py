"""Controls on interpolation, sampling and a fixed error network."""

from itertools import product
import unittest

from .check import maximum
from .compare import Interval, secant
from .model import GRID, Sweep, turning


class ReadingControls(unittest.TestCase):
    def test_interior_extrema(self):
        # The input impedance has constant resistance 1 and reactance -2 to 2.
        # G peaks at X=0 and the stationary values of B are at X=±1.
        self.assertEqual(list(turning(1 - 2j, 4j, "G")), [0.5])
        first, last = sorted(turning(1 - 2j, 4j, "B"))
        self.assertAlmostEqual(first, 0.25, places=14)
        self.assertAlmostEqual(last, 0.75, places=14)
        self.assertEqual(list(turning(2, 0, "G")), [])
        values = {f: 1000 / (1 + 1j * ((f - 405) * 0.8 - 2)) for f in GRID}
        curve = Sweep(values)
        self.assertEqual(curve.zero(), 407.5)
        self.assertEqual(curve.peak(), (407.5, 1000))
        self.assertAlmostEqual(curve(408.75).imag, -500)
        with self.assertRaises(ValueError):
            curve(404)

    def test_sampling_the_same_curve(self):
        self.assertEqual(secant(500, 550, 10, -10), 525)
        for y, z in ((-1, -1), (1, 0), (3, 5)):
            with self.assertRaises(ValueError):
                secant(500, 550, y, z)

    def test_network_upper_bound(self):
        a = Interval(15, 19), Interval(-12, -3)
        b = Interval(20, 26), Interval(-7, 3)
        limit = maximum(a, b)
        for x, y, z, w in product(*(v.ends() for v in (*a, *b))):
            u, v = complex(x, y), complex(z, w)
            self.assertLessEqual(abs((u - v) / (u + v.conjugate())), limit)
        self.assertEqual(maximum((Interval(20, 20),) * 2, (Interval(20, 20),) * 2), 0)
