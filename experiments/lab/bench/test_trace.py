"""Reading tolerances concern the scan, separately from laboratory uncertainty."""

import unittest
from .trace import Axes, Reading, trace, bound
from .check import reflection, YC


class Chart(unittest.TestCase):
    def test_skew(self):
        axes = Axes((0, 0), (100, 10, 1), (5, -50, 5))
        self.assertEqual(axes.coordinates((102, -10)), (1.0, 2.0))
        y = trace(axes, [(90, 9), (102, -10), (110, 11)], 1, 2)
        self.assertEqual(y.center, 2)
        self.assertLess(y.low, 1.5)
        self.assertGreater(y.high, 2.2)
        with self.assertRaisesRegex(ValueError, "bracketed"):
            trace(axes, [(102, -10), (110, 11)], 1, 2)

    def test_envelope(self):
        g = Reading(2.0, 1.8, 2.1)
        b = Reading(-0.2, -0.7, 0.2)
        r = bound(g, b, YC)
        for u in (1.8, 1.95, 2.1):
            for v in (-0.7, 0.0, 0.2):
                self.assertLessEqual(abs(reflection(complex(u, v)) - reflection(2 - 0.2j)), r)
