"""Direct quadrature controls for integral primitives and the Sommerfeld table."""

import unittest

import numpy as np

from experiments.physics.earth.reference import contour

from .axial import K, Path, _charge, _static, crossing, reflected


class AxialTests(unittest.TestCase):
    def test_primitives(self):
        path = Path(np.array([0, 0.003, 0.008, 0.02]), 24)
        a = 0.01
        x = path.samples
        edges = path.edges
        for sign in [-1, 1]:
            d = np.hypot(x[:, None] + sign * x, a)
            v, s = path.mutual(path, 1 / d, 1 / d)
            exact = _static(edges[:, None] + sign * edges, a, ring=False, order=20)
            np.testing.assert_allclose(path.current_integral(exact, sign == 1), v, rtol=2e-11)
            np.testing.assert_allclose(_charge(exact[0], sign == 1), s, rtol=2e-12)

    def test_perpendicular_ring_to_line(self):
        soil = 30 - 37.45j
        gamma = (soil - 1) / (soil + 1)
        vertical = Path(np.array([0, 0.007, 0.026]), 6)
        radial = Path(np.array([0, 0.025, 0.045, 0.10]), 6)
        height, radius = 0.001, 0.0127
        _, actual = crossing(vertical, radial, height, soil, radius)
        z, r = vertical.samples[:, None], radial.samples
        angle = np.pi * np.arange(80) / 40

        def field(z):
            d = np.hypot(z, r)
            rho = abs(r[:, None] - radius * np.exp(1j * angle))
            mean = (1 / np.hypot(z[..., None], rho)).mean(axis=-1)
            return mean + np.expm1(-1j * K * d) / d

        expected = vertical.charge.T @ (field(z) - gamma * field(z + 2 * height)) @ radial.charge
        np.testing.assert_allclose(actual[:, 1:], expected[:, 1:], rtol=1e-12)
        np.testing.assert_array_equal(actual[:, 0], 0)

    def test_sommerfeld(self):
        soil = 30 - 37.45j
        table = reflected(soil)
        for a, b in [
            (0.00026, 0),
            (0.00031, 0.0012),
            (0.00031, 2.7),
            (0.048, 0.223),
            (0.82, 0.56),
            (3.2, 0.132),
        ]:
            actual = np.array([p(a / K, b / K) for p in table])
            expected = contour(a, b, soil)[0]
            np.testing.assert_allclose(actual, expected, rtol=1e-4, atol=1e-6)
