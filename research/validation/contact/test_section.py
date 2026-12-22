"""Independent limits and power tests of the transverse problem."""

import unittest

import numpy as np
from scipy import special

from experiments.physics.jacket.annulus import sheet

from .section import Section, soil_energy, solve


class TransverseTests(unittest.TestCase):
    def test_no_soil(self):
        x = np.geomspace(1e-8, 80, 49)
        section = Section(2, 2, 2.3 - 0.1j, 1)
        np.testing.assert_allclose(
            solve(section, x, 12).charge_potential, sheet(x, 2, section.jacket), rtol=2e-12
        )

    def test_uniform_ring_image(self):
        x = np.geomspace(1e-7, 20, 31)
        section = Section(1.5, 1.5, 1, 30 - 37j)
        i0 = special.i0(x)
        ref = i0 * special.k0(x) - section.gamma * i0**2 * special.k0(3 * x)
        np.testing.assert_allclose(solve(section, x, 0).charge_potential, ref, rtol=1e-12)

    def test_perfect_plane(self):
        for height in [1.1, 1.7, 4.5]:
            section = Section(1.1, height, 1, 1e15)
            value = solve(section, [1e-8], 64).charge_potential
            np.testing.assert_allclose(value, np.arccosh(height), rtol=1e-11)

    def test_soil_and_jacket_loss(self):
        x = np.geomspace(1e-6, 10, 31)
        for height in [2, 2.3, 12]:
            section = Section(2, height, 3 - 0.12j, 30 - 37j)
            modes = solve(section, x, 48)
            self.assertGreater(min(modes.charge_potential.real), 0)
            self.assertGreater(min(modes.jacket_energy), 0)
            loss = -section.soil.imag * soil_energy(section, x, modes)
            loss -= section.jacket.imag * modes.jacket_energy
            np.testing.assert_allclose(modes.charge_potential.imag, loss, rtol=2e-10)

    def test_geometry(self):
        for args in [(1, 1, 1, 30), (2, 1.9, 3, 30), (2, 2, 3, 1j)]:
            with self.assertRaises(ValueError):
                Section(*args)


class ProjectionTests(unittest.TestCase):
    def test_image_of_ring(self):
        from .section import correction

        edges = np.array([0, 0.1, 1.0, 6.0, 50, 200])
        section = Section(2, 2, 1, 30 - 37j)
        obtained = correction(section, edges, 1, order=0, rule=12)
        # Independent real-space integral. Average the separation between
        # a source on one ring and a receiver on its exact image ring.
        angle = np.arange(64) * np.pi / 32
        dist = abs(4 + np.exp(1j * angle)[:, None] + np.exp(1j * angle))

        def primitive(s):
            t = s[..., None, None]
            val = t * np.arcsinh(t / dist) - np.hypot(t, dist)
            axis = s * np.arcsinh(s / 4) - np.hypot(s, 4)
            return val.mean(axis=(-1, -2)) - axis

        matrix = primitive(edges[:, None] - edges)
        exact = section.gamma * np.diff(np.diff(matrix, axis=0), axis=1)
        np.testing.assert_allclose(obtained, exact, atol=5e-9)

    def test_short_pulse_positive(self):
        from .section import correction

        # Average the exact bare static self integral. The log singularity
        # at zero angle is removed analytically by subtracting log(distance).
        section = Section(2, 2, 3, 30 - 37j)
        theta, w = special.roots_legendre(80)
        d = 2 * np.sin(np.pi * (theta + 1) / 4)
        width = 0.1
        right = np.hypot(width, d)
        direct = (width * np.log(width + right) - right + d) @ w
        mirror = 2 * (width * np.arcsinh(width / 4) - np.hypot(width, 4) + 4)
        base = direct - section.gamma * mirror
        naive = base + 2 * width * (1 / section.jacket - 1) * np.log(2)
        self.assertLess(naive.real, 0)
        full = base + correction(section, [0, width], 1, order=48)[0, 0]
        self.assertGreater(full.real, 0)
        self.assertGreater(full.imag, 0)


class IndependentTests(unittest.TestCase):
    def test_charge_layers(self):
        from .controls import layers

        section = Section(1.8, 1.8, 3 - 0.12j, 30 - 37j)
        for x in [0.2, 1.3, 6.0]:
            ref = layers(section, x)
            obtained = solve(section, [x], order=80).charge_potential[0]
            self.assertLess(abs(obtained / ref - 1), 1e-8)

    def test_coated_pec_pair(self):
        from experiments.physics.jacket.pair import potential

        for spacing in [2.002, 2.1, 5.0]:
            section = Section(1.8, 0.9 * spacing, 3 - 0.12j, 1e15)
            ref = potential(spacing, 1.8, section.jacket, 96)
            obtained = solve(section, [1e-8], order=96).charge_potential[0]
            self.assertLess(abs(obtained / ref - 1), 1e-11)
