"""Input invariants for the extra square wire-screen controls."""

import math
from statistics import mean
import unittest

from ..monopole.grid import network
from .check import ARCHIVE, read, rows
from .wire import geometry, HERE
from .wire_check import dataset, wire_screens


class WireSquare(unittest.TestCase):
    def test_area_and_feed(self):
        edges, area = network(6, 2, square=True)
        self.assertEqual(area, 1)
        unit_vertices = {p for e in edges for p in e}
        for a in (-24, 24):
            for b in (-24, 24):
                self.assertIn((a, b), unit_vertices)
        lab, surface = read(ARCHIVE)
        for h, r in lab.items():
            for level in (1, 2):
                deck, n, depth, span, count = geometry(h, float(r["MHz"]), level)
                self.assertAlmostEqual(span, float(surface["square", h]["span_mm"]))
                self.assertEqual((deck.tag, deck.index, deck.absolute), (1, 1, 1))
                segments = [w.split() for w in deck.metal]
                self.assertEqual(sum(int(a[2]) for a in segments), count)
                self.assertAlmostEqual(float(segments[0][8]), span / 1000)
                self.assertEqual(segments[0][6:9], segments[1][3:6])
                self.assertAlmostEqual(float(segments[1][8]), h / 1000)
                self.assertAlmostEqual(2 * span * int(segments[1][2]), h - span)
                # There are four grid branches plus the monopole at the feed.
                touching = 0
                for fields in segments[2:]:
                    a = tuple(map(float, fields[3:6]))
                    b = tuple(map(float, fields[6:9]))
                    self.assertEqual(a[2], 0)
                    self.assertEqual(b[2], 0)
                    self.assertAlmostEqual(
                        math.dist(a, b), 2 * math.pi * float(fields[9]), delta=2e-10
                    )
                    if (0, 0, 0) in (a, b):
                        touching += 1
                        self.assertAlmostEqual(math.dist(a, b), 0.61 / (n * 2**depth))
                self.assertEqual(touching, 4)

    def test_shifted_or_missing_screen_rejected(self):
        observations, _ = read(ARCHIVE)
        saved = rows(HERE / "wire.csv")
        for attr, bad in (
            ("height_mm", "75"),
            ("MHz", "886"),
            ("segments", "1"),
            ("span_mm", "4"),
            ("power_ratio", "NaN"),
        ):
            with self.subTest(attr=attr), self.assertRaises(ValueError):
                wire_screens(observations, [saved[0] | {attr: bad}, *saved[1:]])
        for inputs in (saved[1:], saved + saved[:1]):
            with self.assertRaises(ValueError):
                wire_screens(observations, inputs)

    def test_screen_and_image_columns(self):
        all_rows = list(dataset())
        self.assertEqual(len(all_rows), 36)
        for solver, old, new, failed in [
            ("nec2", 13.94327, 5.55356, 10),
            ("opennec", 13.94422, 5.55502, 10),
            ("default", 13.46332, 2.09614, 0),
        ]:
            data = [r for r in all_rows if r["solver"] == solver]
            self.assertEqual(len(data), 12)
            for name, expected in [("infinite", old), ("square", new)]:
                self.assertAlmostEqual(
                    mean(abs(r[name + "_R_ohm"] - float(r["measured_image_R_ohm"])) for r in data),
                    expected,
                    5,
                )
            self.assertEqual(sum(r["square_abs_defect"] > 0.01 for r in data), failed)


if __name__ == "__main__":
    unittest.main()
