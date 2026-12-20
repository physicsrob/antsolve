"""Small live tests. No stored results or C++ compiler required."""

import unittest

import numpy as np
from scipy import special

from . import model, radiation
from .plate import FACTOR, K, contour


class Clearance(unittest.TestCase):
    def test_retarded_green_function(self):
        t, w = contour(14, 156, tail=False)
        r = np.geomspace(0.055, 2.84, 60)
        a = w @ np.exp(-((t[:, None] * r) ** 2))
        np.testing.assert_allclose(r * a, np.exp(-1j * K * r), rtol=2e-11)

    def test_gaussian_primitives(self):
        grid = model.grid(8, 6)
        for axis in (grid.y, grid.z):
            x, pulse, hat = radiation.samples(axis, 16)
            for t in (0.5j, 0.3 + 0.4j, 4.0):
                g = np.exp(-((t * (x[:, None] - x)) ** 2))
                for f, val, gram in zip(
                    (pulse, hat), axis.potential(t, x), axis.gram(t), strict=True
                ):
                    np.testing.assert_allclose(val, g @ f, atol=1e-12, rtol=1e-12)
                    np.testing.assert_allclose(gram, f.T @ g @ f, atol=2e-11, rtol=1e-12)

    def test_singular_sheet_entry(self):
        # With two cells per side, the only current is Jz = 1-|z|. Its
        # divergence is -sign(z). Integrate their autocorrelations over
        # positive displacements, splitting the origin rectangle by a diagonal.
        t, w = special.roots_legendre(32)
        u, v = np.meshgrid((1 + t) / 2, (1 + t) / 2)
        weights = np.outer(w, w) / 4

        def integrand(a, b):
            r = np.hypot(a, b)
            j = np.where(b < 1, 2 / 3 - b**2 + b**3 / 2, (2 - b) ** 3 / 6)
            d = np.where(b < 1, 2 - 3 * b, b - 2)
            return (2 - a) * (K**2 * j - d) * np.exp(-1j * K * r) / r

        near = 2 * u * (integrand(2 * u, u * v) + integrand(2 * u * v, u))
        far = 2 * integrand(2 * u, 1 + v)
        expected = FACTOR * 4 * np.sum((near + far) * weights)
        a = model.grid(2, 2).matrix(14)
        np.testing.assert_allclose(a, [[expected]], rtol=1e-10)

    def test_power_and_spacing(self):
        plate = model.grid(8, 8)
        a = model.tube(12, 2)
        b = plate.matrix(10)

        def at(gap):
            c = model.coupling(plate, 12, 2, gap, order=10, axial=320)
            return model.solve(a, b, c)

        d, h = 0.015, 0.000025
        result = at(d)
        self.assertLess(result.residual, 2e-10)
        self.assertGreater(result.slope.imag, 700)
        self.assertGreater(result.z.real, 0)
        p = radiation.power(plate, 12, 2, d, result)
        self.assertLess(abs(2 * p / (1 / result.z).real - 1), 1e-7)
        fd = (at(d + h).z - at(d - h).z) / (2 * h)
        self.assertLess(abs(fd / result.slope - 1), 2e-5)

    def test_direct_cross_block(self):
        # One axial order. Compare the axial, hoop and charge contributions
        # against the physical kernel at a larger separation for fast quadrature.
        sheet = model.grid(4, 2, focus=False)
        gap = 0.25
        c = model.coupling(sheet, 1, 1, gap, order=12, axial=48)
        t, w = special.roots_legendre(40)
        theta, phi = np.meshgrid(t * np.pi / 2, np.arange(8) * np.pi / 4)
        x, y = (model.RHO * a.ravel() for a in (np.cos(phi), np.sin(phi)))
        z = np.sin(theta).ravel()
        weight = np.tile(w * np.pi / 16, 8)
        axial = weight * (1 - z * z) * np.cos(phi).ravel()
        divergence = -weight * z * np.cos(phi).ravel()
        hoop = y * divergence
        u, py, hy = radiation.samples(sheet.y, 14)
        v, pz, hz = radiation.samples(sheet.z, 14)
        ygrid, zgrid = (a.ravel() for a in np.meshgrid(u, v, indexing="ij"))
        longitudinal = np.outer(py[:, 0], hz[:, 0]).ravel()
        transverse = np.outer(hy[:, 0], pz[:, 0]).ravel()
        dx = x[:, None] + gap / model.L
        r = np.sqrt(dx**2 + (y[:, None] - ygrid) ** 2 + (z[:, None] - zgrid) ** 2)
        g = FACTOR * np.exp(-1j * K * r) / r
        dg = -g * dx * (1 + 1j * K * r) / (r**2 * model.L)
        # I1 carries axial current and negative hoop current. D1 carries
        # positive hoop current and divergence. The first z hat falls at pz.
        expected = (
            K**2 * (axial @ g @ longitudinal),
            -(K**2) * (hoop @ dg @ transverse),
            divergence @ dg @ np.outer(py[:, 0], pz[:, 0]).ravel(),
        )
        actual = (c.mutual[1, 0], c.vector_slope[1, 2], c.charge_slope[2, 0])
        np.testing.assert_allclose(actual, expected, atol=2e-10, rtol=2e-8)


if __name__ == "__main__":
    unittest.main()
