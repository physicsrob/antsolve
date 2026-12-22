"""Independent direct integrations for the circular reference."""

from math import pi
from unittest import TestCase

import numpy as np

from .torus import kernel, reference


class CircularReference(TestCase):
    def test_angular_green_and_normal_derivative(self):
        phi = np.arange(4096) * (2 * pi / 4096)
        for r, s, alpha, delta in ((0.6, 0.6, 1.4, 0.1), (0.5, 0.07, 2, 3)):
            rho, z = 1 + r * np.cos(alpha), r * np.sin(alpha)
            x, y = 1 + s * np.cos(alpha + delta), s * np.sin(alpha + delta)
            d = np.sqrt((rho - x) ** 2 + (z - y) ** 2 + 2 * rho * x * (1 - np.cos(phi)))
            dn = ((rho - x * np.cos(phi)) * np.cos(alpha) + (z - y) * np.sin(alpha)) / d
            for k in (0, 1.24 - 0.1j):
                value = 0.5 * rho * x * np.cos(phi) * np.exp(-1j * k * d) / d
                slope = value * (np.cos(alpha) / rho - (1 / d + 1j * k) * dn)
                calculated = kernel(r, s, np.array([alpha]), np.array([delta]), k)
                np.testing.assert_allclose(
                    np.ravel(calculated), [value.mean(), slope.mean()], atol=1e-12, rtol=1e-11
                )

    def test_air_interface_and_loss(self):
        def solve(outer, eps):
            return reference(0.004, 0.0003175, outer, 31, eps, modes=8, order=24)

        z, heat, radiation = solve(0.00185, 1)
        air = solve(0.0012, 1)
        np.testing.assert_allclose(z, air[0], atol=1e-10, rtol=1e-11)
        self.assertLess(abs(heat / radiation), 1e-8)
        loaded, heat, radiation = solve(0.00185, 2.3)
        self.assertLess(abs(heat / radiation), 1e-8)
        self.assertGreater(abs(z - loaded), 1e-4)
        _, heat, radiation = solve(0.00185, 2.3 - 0.01j)
        self.assertGreater(min(heat, radiation), 0)

    def test_heat_by_volume_integral(self):
        # Check the Poynting difference even when the dissipated power
        # is small beside radiation and near the tightest bend.
        a, b, eps = 0.0003175, 0.0018542, 2.3 - 0.01j
        k = 0.08999 / (b * np.sqrt(abs(eps)))
        for radius in (1.5 * b, 0.2032 / (2 * pi)):
            with self.subTest(radius=radius):
                reference(radius, a, b, k, eps, modes=14, order=32, volume=True)
