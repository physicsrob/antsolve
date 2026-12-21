"""Geometric controls for the fixed-network test."""

from cmath import exp
from math import pi
import unittest

from .check import reflection
from .passive import closest, distance, gap_at_error, necessary_error
from .trace import Reading


class FixedNetwork(unittest.TestCase):
    def test_series_reactance_and_resistance(self):
        a, b = complex(1.3, 0.5), complex(7.8, -3.1)
        original = distance(reflection(a), reflection(b))
        self.assertAlmostEqual(original, distance(reflection(a + 4j), reflection(b + 4j)))
        self.assertLess(distance(reflection(a + 4), reflection(b + 4)), original)
        self.assertAlmostEqual(original, abs(a - b) / abs(a + b.conjugate()))
        self.assertAlmostEqual(original, distance(reflection(1000 / a), reflection(1000 / b)))

    def test_minimum_is_in_the_middle_of_an_edge(self):
        a, b = Reading(2.5, 2, 3), Reading(5, 4, 6)
        x, y = Reading(5, 1, 10), Reading(-1, -2, 0)
        self.assertAlmostEqual(closest((a, b), (x, y)), abs(3 - 5 + 4j) / abs(3 + 5 + 4j))
        self.assertEqual(closest((a, b), (x, b)), 0)
        with self.assertRaises(ValueError):
            closest((Reading(0, -1, 1), b), (x, y))

    def test_disk_intersection_matches_real_diameter(self):
        a, b, e = 0.98, 0.45, 0.05
        # The closest points are on the same diameter. A's uncertainty
        # disk reaches outside the physical disk and still poses no problem.
        limit = distance(a - e, b + e)
        for k in range(8):
            t = exp(k * pi * 0.25j)
            self.assertAlmostEqual(gap_at_error(a * t, b * t, limit, e), 0)
            self.assertAlmostEqual(necessary_error(a * t, b * t, limit), e)
        self.assertAlmostEqual(necessary_error(a, b, 0), (a - b) / 2)
        self.assertAlmostEqual(necessary_error(a, 0, 0), a / 2)
        self.assertEqual(necessary_error(a, b, distance(a, b)), 0)
