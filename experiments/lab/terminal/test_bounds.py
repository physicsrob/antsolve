"""Independently challenge the conservative elimination of port parameters."""

from itertools import product
from random import Random
import unittest

from ..delta.curves import HERE, tracks
from .bounds import ascending, envelope, screen, value


class PortBoxes(unittest.TestCase):
    def test_rectangles(self):
        rng = Random(6946)
        for a, b in [(-7, -1), (-2, 9), (0, 6), (-2, 0), (0, 0), (2, 8)]:
            for r, t in [(0.2, 8), (1, 2), (2, 2), (10, 50)]:
                low_g, high_g = envelope(True, r, t, a, b)
                low_b, high_b = envelope(False, r, t, a, b)
                for R, X in [
                    *product((r, t), (a, b)),
                    *[(rng.uniform(r, t), rng.uniform(a, b)) for _ in range(30)],
                ]:
                    z = 1000 / complex(R, X)
                    self.assertTrue(low_g - 1e-10 <= z.real <= high_g + 1e-10)
                    self.assertTrue(low_b - 1e-10 <= z.imag <= high_b + 1e-10)

    def test_actual_point_must_survive(self):
        curve = tracks(HERE)["inch"]
        for params in ((1, 0, 0, 0), (1.01, 5, 4, 0.07), (0.9, 25, 10, 2), (1.10, 0, 0, 0)):
            data = []
            for i, x in enumerate([0.405, 0.413, 0.421, 0.439, 0.447, 0.451]):
                y = value(curve, x, *params)
                for part, ordinate in (("G", y.real), ("B", y.imag)):
                    data.append((part, x + (-1) ** i * 0.001, ordinate, 0.001, 0.001))
            self.assertIsNotNone(screen(curve, data, pad=0)[2])
        with self.assertRaises(RuntimeError):
            screen(curve, data, budget=1)

    def test_monotone_guard(self):
        curve = tracks(HERE)["inch"]
        with self.assertRaises(ValueError):
            ascending(curve, 0.1, 0.6)
        flipped = type(curve)({x: -y for x, y in curve.points.items()})
        with self.assertRaises(ArithmeticError):
            ascending(flipped, 0.4, 0.45)
