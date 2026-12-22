"""Run the geometry and marker checks without a frequency sweep."""

from math import pi
import unittest

import numpy as np

from .model import BLOCK, COATED, Mesh, square


class Geometry(unittest.TestCase):
    def test_dimensions(self):
        for loop in (COATED, BLOCK):
            for bend, span in ((1.5, 1), (2, 1), (3, 1), (2, 0.5), (2, 2)):
                with self.subTest(loop=loop, bend=bend, span=span):
                    port = square(loop, bend=bend, span=span)
                    wire = port.surface
                    self.assertTrue(wire.closed)
                    self.assertEqual(wire.panels, 62)
                    self.assertEqual(wire.a, loop.radius)
                    self.assertAlmostEqual(wire.length.sum(), loop.perimeter)
                    self.assertEqual(wire.joint[0, 0], wire.joint[-1, 1])
                    curve = np.linalg.norm(wire.curvature, axis=1)
                    radius = bend * (loop.jacket_radius or loop.radius)
                    self.assertAlmostEqual(1 / curve.max(), radius)
                    self.assertAlmostEqual(curve @ wire.length, 2 * pi)
                    half = (loop.perimeter - 2 * pi * radius) / 8 + radius
                    maxima = np.abs(wire.origin).max(axis=0)
                    np.testing.assert_allclose(maxima, (half, 0, half))
                    self.assertAlmostEqual(port.drive @ wire.length, 1)
                    first, last = np.flatnonzero(port.drive)
                    width = span * loop.span
                    z = wire.frame(last, 1)[0][2]
                    self.assertAlmostEqual(z, width / 2)
                    self.assertAlmostEqual(wire.origin[first, 2], -width / 2)
                    self.assertAlmostEqual(wire.origin[first, 0], half)
                    np.testing.assert_allclose(wire.tangent[first], (0, 0, 1))

    def test_finer_wire(self):
        for loop in (COATED, BLOCK):
            fine = square(loop, Mesh(half=12, turn=6, drive=4))
            self.assertEqual(fine.surface.panels, 124)
            self.assertAlmostEqual(fine.surface.length.sum(), loop.perimeter)
            self.assertAlmostEqual(fine.drive @ fine.surface.length, 1)


class Readings(unittest.TestCase):
    def test_dot_selection(self):
        from .samples import allowances, dots, observed_zero, window

        self.assertEqual(
            [len(list(dots(load))) for load in ("jacket", "empty", "ptfe", "high")],
            [5, 3, 3, 6],
        )
        self.assertEqual(observed_zero("jacket"), 0.97117)
        self.assertEqual(allowances("jacket", "G"), (0.01011, 0.095))
        self.assertEqual(allowances("jacket", "B"), (0.00983, 0.158))
        k_max = max(window("jacket")) * 2 * pi / COATED.perimeter
        self.assertLess(k_max * COATED.jacket_radius * 2.3**0.5, 0.09)
        reference = observed_zero("empty")
        for name, shift in (("ptfe", -1.52), ("high", -9.38)):
            actual = 100 * (observed_zero(name) / reference - 1)
            self.assertAlmostEqual(actual, shift, places=2)

    def test_crossing(self):
        from .run import crossing

        def evaluate(role, x):
            y = 1000 / (50 + 1j * (x**2 - 1) * 100)
            return {"role": role, "x": x, "G_mS": y.real, "B_mS": y.imag}

        rows = list(crossing(evaluate, (0.9, 1.1)))
        self.assertEqual(rows[-1]["role"], "zero")
        self.assertLess(abs(rows[-1]["x"] - 1), 1e-5)
        self.assertLess(abs(rows[-1]["B_mS"]), 0.005)
        with self.assertRaisesRegex(ValueError, "descending"):
            list(crossing(evaluate, (0.7, 0.8)))


if __name__ == "__main__":
    unittest.main()
