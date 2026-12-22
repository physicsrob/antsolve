"""Fixture geometry controls, independent of the archived reactance traces."""

import unittest

from ..square.wire import geometry
from .cut import cut_tube, cut_wire


class Cut(unittest.TestCase):
    def test_wire(self):
        deck = geometry(295, 238.89, 1)[0]
        for height in (280, 310):
            second = cut_wire(deck, height)
            self.assertEqual(second.metal[0], deck.metal[0])
            self.assertEqual(second.metal[2:], deck.metal[2:])
            expected = deck.metal[1].split()
            expected[8] = f"{height / 1000:.10g}"
            self.assertEqual(second.metal[1].split(), expected)

    def test_tube(self):
        import numpy as np
        from ..square.model import geometry as sheet, grid
        from ..square.sector import eighth

        full, span = sheet(0.295, grid(0.295, 238.89, 0))
        original = eighth(full)
        for height in (280, 310):
            second = cut_tube(original, span, height)
            check = eighth(cut_tube(full, span, height))
            a, b = original.surface, second.surface
            np.testing.assert_array_equal(check.surface.points, b.points)
            np.testing.assert_array_equal(original.drive, second.drive)
            np.testing.assert_array_equal(a.mapping, b.mapping)
            np.testing.assert_array_equal(a.points[:, :2], b.points[:, :2])
            za, zb = a.points[:, 2], b.points[:, 2]
            self.assertAlmostEqual(zb.max(), height / 1000)
            base = za <= 2 * span
            np.testing.assert_array_equal(za[base], zb[base])
            end = za >= 0.295 - 2 * span
            np.testing.assert_allclose(za[end] - za.max(), zb[end] - zb.max(), atol=1e-13)
