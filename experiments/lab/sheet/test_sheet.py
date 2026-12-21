"""Focused geometry tests and a missing magnetic-source control."""

import unittest
from dataclasses import replace

import numpy as np

from ...assembly.feed.operators import surface
from .solve import COARSE, EPSILON, SPAN, TIP, bare, outline, power, transmission
from .study import CENTRE, current


def omit_source():
    sheet = outline(COARSE, CENTRE)
    wrong = replace(sheet, prescribed=0)
    air = surface(sheet.contour)
    dielectric = surface(sheet.contour, EPSILON)
    transparent_error = transmission(wrong, air, air)[0] - bare(sheet, air)[0]
    y, ca, _, _ = transmission(wrong, air, dielectric)
    flux = power(wrong, ca)[0]
    return abs(transparent_error) * 1000, y * 1000, 2 * flux / y.real - 1


class SheetTest(unittest.TestCase):
    def test_quadratic_trace(self):
        sheet = outline(COARSE, CENTRE)
        g = sheet.contour
        # A manufactured jump I(z) = 1 - (z / TIP)^2 has zero rim
        # current and an analytically known feed-span average.
        n = len(sheet.contact) // 2
        half = g.count // 2
        nodes = np.r_[g.start[half - n : half, 1] / sheet.scale, 0.0]
        q = np.zeros(g.size)
        q[sheet.contact[::2]] = (np.diff(nodes) / (2 * TIP)) ** 2
        q[sheet.contact[1::2]] = 1 - (nodes[1:] / TIP) ** 2
        for d in [0, 0.1, 4, 8, TIP]:
            self.assertAlmostEqual(current(sheet, q, d), 1 - (1 - d / TIP) ** 2, places=12)
        self.assertAlmostEqual(sheet.weights @ q, 1 - (SPAN / TIP) ** 2 / 12, places=12)
        self.assertAlmostEqual((g.D @ q).sum() / 2, 0, places=12)

    def test_transparency_alone_cannot_check_drive(self):
        ghost, y, balance = omit_source()
        self.assertLess(ghost, 1e-8)
        self.assertTrue(np.isfinite(y) and np.isfinite(balance))
        self.assertGreater(abs(balance), 1e-4)


if __name__ == "__main__":
    unittest.main()
