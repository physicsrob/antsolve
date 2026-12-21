"""Aperture sign, evanescent decay, lossless balance and static end loading."""

from math import pi
import unittest

import numpy as np

from .static import cylinder
from .yee import A, B, C, H, Grid, Line, Model, axial_mesh, outgoing


class Vacuum(unittest.TestCase):
    def test_exact_incoming_wave_in_unbroken_coax(self):
        line = Line(np.linspace(A, B, 11), H / 10)
        matrix, drive, frame = line.terms(2 * pi * 2.18 / C)
        # Extend the aperture by one cell with no discontinuity and terminate it
        # exactly above. The two leads have the same outgoing operator.
        k = 2 * pi * 2.18 / C
        mass = line.weights * line.dz
        # The upper lead is displaced by half a cell from the first centre.
        wave = frame * np.ones(len(line.weights))
        np.testing.assert_allclose((2 * matrix) @ wave - k * k * mass * wave, drive, atol=1e-13)
        self.assertLess(abs(line.reflection(wave, frame)), 1e-12)
        # A short at the aperture sets odd E and even H about the reference.
        self.assertLess(abs(line.reflection(wave + frame.conjugate(), frame) + 1), 1e-12)

    def test_discrete_dispersion_relation(self):
        cosine = np.array([-0.25, 0, 0.9, 1, 1.00001, 2, 1e5])
        with np.errstate(all="raise"):
            ratio = outgoing(cosine)
        np.testing.assert_allclose(ratio + 1 / ratio, 2 * cosine, atol=3e-14)
        self.assertTrue((ratio[:3].imag < 0).all())
        self.assertTrue((abs(ratio[4:]) < 1).all())

    def test_equal_local_cost_and_fixed_tip(self):
        for zone in ("middle", "tip"):
            z = axial_mesh(80, 3 * H, zone)
            self.assertEqual(len(z), len(axial_mesh(10, 3 * H, "all")) + 28)
            self.assertIn(H, z)
            self.assertEqual(z[0], 0)

    def test_recorded_coarse_field_and_flux(self):
        r = Model(Grid()).observe(2.12)
        self.assertLess(abs(r.gamma - (-0.02643093 - 0.02664734j)), 1e-7)
        self.assertAlmostEqual(r.flux + abs(r.gamma) ** 2, 1, places=10)

    def test_end_loading(self):
        a = cylinder(3 * H, 1, 10)
        b = cylinder(3 * H, 1, 80, region="tip")
        for row in (a, b):
            self.assertAlmostEqual(row["charge_pC"], row["twice_energy_pJ"], places=9)
        self.assertGreater(a["charge_pC"] - b["charge_pC"], 0.009)
