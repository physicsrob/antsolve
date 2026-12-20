"""Local checks independent of the surface current solve."""

import unittest

import numpy as np
from scipy.special import roots_legendre

from .kernel import rings, source_self
from .geometry import Geometry, Resolution


class GreenTests(unittest.TestCase):
    def test_terminal_flux(self):
        g = Geometry(Resolution())
        # Integrate the signed divergence on each component separately.
        # A unit gap current deposits opposite charge on the two rods.
        for sl, sign in [
            (slice(0, g.collar), -1),
            (slice(g.collar, 2 * g.collar), 1),
            (slice(2 * g.collar, None), 0),
        ]:
            integral = g.D[sl].toarray().sum(0) / 2
            np.testing.assert_allclose(integral[: g.unknowns], 0, atol=1e-15)
            np.testing.assert_allclose(integral[g.unknowns :], sign, atol=1e-15)

    def test_angular_average(self):
        x, w = roots_legendre(160)
        r = np.array([1, 0.5, 1, 1, 0.25])
        s = np.array([1, 1, 2, 1, 0.25])
        z = np.array([0.001, 0.01, 1, 10, 250])
        d2 = (r - s) ** 2 + z * z
        phi = np.pi * ((x + 1) / 2) ** 3
        weight = w * 1.5 * ((x + 1) / 2) ** 2
        for k in (0.006, 0.006 * np.sqrt(2 - 0.1j)):
            R = np.sqrt(d2[:, None] + 4 * (r * s)[:, None] * np.sin(phi / 2) ** 2)
            G = np.exp(-1j * k * R) / (4 * np.pi * R)
            h = -(1 + 1j * k * R) * G / R**2
            direct = [
                G @ weight,
                G @ (weight * np.cos(phi)),
                h @ (weight * np.cos(phi)),
                h @ (weight * 2 * np.sin(phi / 2) ** 2),
            ]
            np.testing.assert_allclose(rings(k, r, s, d2), direct, rtol=5e-10, atol=1e-15)

    def test_cylinder_work(self):
        # Integrate axial separation exactly at zero frequency. The
        # leading radiating part at low frequency is independent of radius.
        x, w = roots_legendre(180)
        gap = 2.0
        for b in (0.25, 0.5, 0.75):
            r = b * (1 + x)
            area = 2 * b * b * np.arccos(r / (2 * b)) - 0.5 * r * np.sqrt(4 * b * b - r * r)
            axial = gap * np.arcsinh(gap / r) - np.hypot(gap, r) + r
            direct = b * (w @ (r * area * axial)) / (np.pi * b * b) ** 2
            np.testing.assert_allclose(source_self(0, gap, b, b, 32), direct, rtol=2e-8)
            for c in (0.25, 0.5, 0.75):
                k = 1e-5
                np.testing.assert_allclose(
                    source_self(k, gap, b, c, 32).imag, -k * gap**2 / (4 * np.pi), rtol=1e-9
                )
