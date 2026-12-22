"""Offline checks on stored measurements, wire screens and frozen predictions."""

from collections import Counter
from io import StringIO
from math import log10, pi, sin
from statistics import mean
import unittest

from .grid import fortran_cards, grid, network, power
from .open_grids import matched, reference
from .score import ORDER, dataset, plane_values, read, reflection, write_csv


class FrequencyAndDelay(unittest.TestCase):
    def test_complex_interpolation(self):
        row = dict(MHz=1.25, lo_Hz=1000000, hi_Hz=1500000, lo_re=0.6, hi_re=0, lo_im=0, hi_im=0.6)
        self.assertAlmostEqual(read(row), 0.3 + 0.3j)
        self.assertAlmostEqual(read(dict(row, MHz=1)), 0.6)
        for invalid in [dict(MHz=1.5), dict(lo_Hz=500000), dict(hi_re="NaN"), dict(lo_re=3)]:
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                read({**row, **invalid})

    def test_signed_plane_rotation(self):
        # A distance of lambda/8 rotates reflection by a quarter turn, twice the line phase.
        for offset, sign in [(125, 1), (-125, -1), (0, 0)]:
            z = plane_values(0.3, 299.792458, offset)
            expected = 0.3j * sign if sign else 0.3
            self.assertAlmostEqual(reflection(z["corrected"]), expected)
            self.assertAlmostEqual(reflection(z["raw"]), 0.3)
            self.assertAlmostEqual(reflection(z["reversed"]), expected.conjugate())


class DiskMesh(unittest.TestCase):
    def test_junctions(self):
        edges, area = network(6, 4)
        degrees = Counter(v for edge in edges for v in edge)
        self.assertEqual(set(degrees.values()), {2, 3, 4})
        self.assertEqual(area, network(6, 0)[1])
        covered = set()
        for (x, y), (u, v) in edges:
            dx, dy = int(u > x), int(v > y)
            self.assertEqual(dx + dy, 1)
            for i in range(u - x + v - y):
                p = (x + i * dx, y + i * dy)
                if i:
                    self.assertNotIn(p, degrees)
                self.assertNotIn((p, dx), covered)
                covered.add((p, dx))

    def test_wire_card_width(self):
        deck = grid(0.45, 1199.2, 0.00025, 0.0575, 2)[0]
        cards = deck.render("nec2", 1199.2)
        compact = fortran_cards(cards)
        self.assertLessEqual(max(map(len, compact.splitlines())), 79)
        self.assertEqual(compact.count("GW "), len(deck.metal))
        self.assertEqual(fortran_cards(compact), compact)
        with self.assertRaises(ValueError):
            fortran_cards("CM " + "x" * 80)

    def test_angular_quadrature(self):
        # The mean gain is one for both an isotropic source and a short dipole.
        for dipole in (False, True):
            gain = {}
            for i in range(121):
                linear = 1.5 * sin(pi * i / 120) ** 2 if dipole else 1
                for j in range(21):
                    gain[1.5 * i, 2.25 * j] = 10 * log10(max(1e-32, linear))
            for spacing in (1, 2):
                self.assertAlmostEqual(power(gain, spacing), 1, delta=1e-6)


class Campaign(unittest.TestCase):
    def test_saved_predictions(self):
        data = list(dataset())
        self.assertEqual(len(data), 14)
        self.assertEqual({len(v) for v in data}, {19})
        for name, expected in zip(ORDER, (0.033367, 0.033370, 0.011401, 0.011338), strict=True):
            self.assertAlmostEqual(mean(v[name, "nominal"]["abs_error"] for v in data), expected, 6)
        stream = StringIO()
        write_csv(stream, data)
        self.assertEqual(len(stream.getvalue().splitlines()), 267)
        for v in data:
            for name in ORDER[:2]:
                for model in ("coarser", "nominal"):
                    row = v[name, model]
                    ratio = float(row["power_ratio"])
                    self.assertTrue(0.77 < ratio < 0.93)
                    self.assertLess(abs(ratio - float(row["coarse_power_ratio"])), 0.00013)
            for name in ORDER:
                row = v[name, "nominal"]
                for sign in ("raw", "corrected", "reversed"):
                    z = complex(row[f"{sign}_R_ohm"], row[f"{sign}_X_ohm"])
                    self.assertAlmostEqual(abs(reflection(z)), row["measured_abs_S11"])

    def test_previous_cases_and_common_grid(self):
        earlier = list(reference())
        self.assertEqual(len(earlier), 4)
        self.assertAlmostEqual(mean(abs(v[0] - v[3]) for _, v in earlier), 1.588625, 6)
        both = list(matched())
        self.assertEqual([n for n, _ in both], [191, 319])
        for _, (dx, onec, default) in both:
            self.assertAlmostEqual(dx[0], onec[0], delta=0.001)
            self.assertLess(max(dx[1], onec[1]), 0.93)
            self.assertAlmostEqual(default[1], 1, delta=0.0001)
            self.assertGreater(default[0].imag - earlier[0][1][0].imag, 4)


if __name__ == "__main__":
    unittest.main()
