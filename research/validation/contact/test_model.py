"""Checks on fields, solved currents, power and geometric limits."""

import unittest

import numpy as np

from .axial import Path
from .controls import evanescent, triangle
from .power import evaluate
from .model import Fixture, Grid, _impedance, solve


class AntennaTests(unittest.TestCase):
    def test_short_wire_at_tangency(self):
        f = Fixture()
        p = Path(np.linspace(0, 0.025, 3), 8)

        def own(e):
            return _impedance(p, p, p.own(f.core_m, f.height, e, vertical=False))[1, 1]

        ref = triangle(p.edges[-1], f.height, f.section.soil)
        measured = own(f.section.soil) - own(1)
        np.testing.assert_allclose(measured, ref, rtol=2e-7)
        np.testing.assert_allclose(measured.real, ref.real, rtol=2e-7)

    def test_radiation_in_air(self):
        result = solve(Fixture(ground=(1, 0)), Grid(24))
        sky, down = result.propagating()
        self.assertGreater(sky, 0)
        self.assertGreater(down, 0)
        self.assertAlmostEqual((sky + down) / result.accepted, 1, places=7)

    def test_elevated_flux(self):
        f = Fixture(lift_m=1.2192 - Fixture().height, jacket=1)
        result = solve(f, Grid(24))
        sky, far = result.propagating()
        close = evanescent(result)
        self.assertGreater(min(sky, far, close), 0)
        self.assertLess(abs((sky + far + close) / result.accepted - 1), 1e-5)

    def test_distant_jacket(self):
        f = Fixture(lift_m=0.1524 - Fixture().height)
        near = solve(f, Grid(24))
        isolated = solve(f, Grid(24, isolated=True))
        # The image charge of the tube must have the same radius
        # in the self and cross terms. A line in one block only
        # yields a negative work eigenvalue of order 0.01 ohm.
        self.assertGreater(isolated.min_work, -1e-8 * isolated.max_work)
        self.assertLess(abs(near.z - isolated.z), 1e-4)

    def test_kirchhoff(self):
        result = solve(Fixture(), Grid(24))
        self.assertEqual(result.current_v[-1], 0)
        self.assertEqual(result.current_r[-1], 0)
        self.assertEqual(result.current_v[0], -4 * result.current_r[0])
        self.assertEqual(result.current_r[0], result.current_r[1])
        self.assertLess(result.residual, 2e-8)
        self.assertGreater(result.min_charge, 0)
        # Several high-order currents have essentially zero real work.
        # Keep both extrema of the unmodified real form in the evidence.
        self.assertGreater(result.min_work, -1e-11 * result.max_work)
        self.assertGreater(result.accepted, sum(result.propagating()))
        self.assertLess(abs(evaluate(result).balance), 6e-5)

    def test_overlap(self):
        with self.assertRaises(ValueError):
            Fixture(lift_m=-0.0001)
        with self.assertRaises(ValueError):
            Fixture(hub_m=0.012)
        with self.assertRaises(ValueError):
            solve(Fixture(hub_m=0.015), count=64)
