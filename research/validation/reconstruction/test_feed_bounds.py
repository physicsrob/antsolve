"""Pairwise feed diagnostics in physical impedance and admittance units."""

from cmath import exp
from math import pi
import unittest

from .feed_bounds import floor, line_floor, separation, span, trials


class FeedBounds(unittest.TestCase):
    def test_resistance_intervals(self):
        # Contraction may collapse the readings onto one another. The
        # nearest touch of two real intervals is their common midpoint.
        self.assertAlmostEqual(floor(50, 60, 0), 5)
        self.assertAlmostEqual(floor(50, 60, 6 / 110), 2)
        self.assertAlmostEqual(floor(50, 60, 14 / 110, lossless=True), 2)
        self.assertEqual(floor(50, 60, 14 / 110), 0)
        self.assertEqual(floor(50, 60, separation(50, 60)), 0)

    def test_scope_and_converter(self):
        for a, b in ((46 - 2j, 50 + 2j), (41 + 9j, 19 - 8j)):
            self.assertAlmostEqual(separation(a, b), separation(1000 / a, 1000 / b))
            self.assertAlmostEqual(separation(a, b), separation(2 * a + 3j, 2 * b + 3j))
            self.assertLess(separation(a + 2, b + 2), separation(a, b))
        with self.assertRaises(ValueError):
            separation(0, 10)
        with self.assertRaises(ValueError):
            floor(40, 44, 1.1)
        with self.assertRaises(ValueError):
            span(40, 44, 40)

    def test_full_circle_sampling_reaches_the_plane_only_floor(self):
        for observed, predicted in ((53 + 5j, 38 - 2j), (42 - 2j, 47 + 2j), (51, 50)):
            g = (predicted - 50) / (predicted + 50)
            low = line_floor(observed, predicted, 50)
            grid = (exp(2j * pi * i / 4096) * g for i in range(4096))
            best = min(abs(observed - 50 * (1 + u) / (1 - u)) for u in grid)
            self.assertLessEqual(low, best + 1e-12)
            self.assertAlmostEqual(low, best, delta=0.0001)

    def test_disk_extrema_against_cartesian_product(self):
        a, b, r = 31 + 7j, 21 - 2j, 1.75
        lo, hi = span(a, b, r)
        z = [r * exp(2j * pi * i / 128) for i in range(128)]
        grid = [separation(a + x, b + y) for x in z for y in z]
        self.assertGreaterEqual(min(grid), lo - 1e-12)
        self.assertLessEqual(max(grid), hi + 1e-12)
        self.assertAlmostEqual(min(grid), lo, delta=5e-5)
        self.assertAlmostEqual(max(grid), hi, delta=5e-5)

    def test_all_pairs_are_same_frequency_and_use_both_observations(self):
        scans = list(trials())
        self.assertEqual(len(scans), 3 + 8)
        for _, _, _, values in scans:
            a, b = values["measured"]
            for first, second in values.values():
                d = separation(first, second)
                r = floor(a, b, d)
                self.assertAlmostEqual(r, floor(b, a, d))
                self.assertLessEqual(r, floor(a, b, d, lossless=True) + 1e-12)
                self.assertLessEqual(r, max(abs(a - first), abs(b - second)) + 1e-12)


if __name__ == "__main__":
    unittest.main()
