"""Analytic controls for the mesh study's observation integrals."""

import unittest
from math import pi

import numpy as np

from compatibility.validation.mesh.laws import cube, disk, sphere


class MaxwellIntegrals(unittest.TestCase):
    def test_outgoing_flux(self):
        # Manufactured transverse fields with intensity proportional to sin²(theta).
        center = np.array([0.1, -1, 0.6])
        eta = 370

        def observe(points):
            delta = points - center
            r = np.linalg.norm(delta, axis=1, keepdims=True)
            normal = delta / r
            transverse = np.array([0, 0, 1]) - normal[:, 2:] * normal
            e = (1 + 1j) * transverse / r
            return e, np.cross(normal, e) / eta

        for radius in (0.25, 2):
            power = sphere(observe, center, radius, 4)
            self.assertAlmostEqual(power, 8 * pi / (3 * eta), places=14)

    def test_plane_wave_and_reversed_magnetic_field(self):
        center = np.array([0.3, -1, 0.6])
        k, eta = 5.3, 2.4
        direction = np.array([2, -3, 1]) / np.sqrt(14)
        polarization = np.ones(3) / np.sqrt(3)

        def observe(points):
            phase = np.exp(-1j * k * (points @ direction))
            e = (1 + 1j) * phase[:, None] * polarization
            return e, np.cross(direction, e) / eta

        def flipped(points):
            e, h = observe(points)
            return e, -h

        # Net power and both Gauss integrals are blind to this sign error.
        for observer, mismatch in ((observe, 0), (flipped, 2)):
            result = cube(observer, center, 0.45, 12, k, eta)
            for key in ("gauss_E_Vm", "gauss_H_Am", "net_W"):
                self.assertAlmostEqual(result[key], 0, places=13)
            self.assertGreater(result["abs_faces_W"], 0)
            for key, ref in (("faraday_V", "emf_V"), ("ampere_A", "displacement_A")):
                self.assertGreater(result[ref], 0)
                self.assertAlmostEqual(result[key] / result[ref], mismatch, places=13)

    def test_standing_wave_reactive_flux(self):
        k, eta, side = 3.1, 2.4, 0.45

        def observe(points):
            kz = k * points[:, 2:]
            e = 2 * np.cos(kz) * np.array([1, 0, 0])
            h = -2j * np.sin(kz) * np.array([0, 1, 0]) / eta
            return e, h

        result = cube(observe, np.zeros(3), side, 10, k, eta)
        expected = 2 * side**2 * np.sin(k * side) / eta
        self.assertAlmostEqual(result["net_W"], 0, places=13)
        self.assertAlmostEqual(result["reactive_flux_var"], expected, places=13)
        self.assertAlmostEqual(result["reactive_residual_var"], 0, places=13)

    def test_ampere_disk_with_displacement_current(self):
        # Manufacture the Ampère relation alone on a skew circular section.
        center = np.array([0.1, -1, 0.6])
        normal = np.array([1, 2, -2]) / 3
        a, r, k, eta = 0.19, 0.64, 4.3, 12.8
        current = 0.4 - 0.75j
        amplitude = 2 + 1j

        def observe(points):
            offset = points - center
            rho = np.linalg.norm(offset, axis=1, keepdims=True)
            self.assertTrue(np.all(rho > a))
            e = amplitude * ((rho / a) ** 2 - 1) * normal
            tangent = np.cross(normal, offset / rho)
            h = current / (2 * pi * rho) + (1j * k / eta) * amplitude * (rho**2 - a**2) ** 2 / (
                4 * rho * a**2
            )
            return e, h * tangent

        loop, disp = disk(observe, center, normal, a, r, 4, k, eta)
        exact = (1j * k / eta) * amplitude * pi * (r**2 - a**2) ** 2 / (2 * a**2)
        self.assertAlmostEqual(disp, exact, places=13)
        self.assertAlmostEqual(loop - disp, current, places=13)


if __name__ == "__main__":
    unittest.main()
