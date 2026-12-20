"""Small controls independent of the saved evidence tables."""

import unittest

import numpy as np

from ..mie import reaction
from ..reflector.study import line_elements
from . import model as m
from .study import panel_power, relative, translated


def ring_control(a, body, case, matrix):
    """Same four-point average on both wire tests, compared to a spectral tube."""
    z, _ = m.mie(a, m.waves(a, degree=32, rings=4))
    y, _, _ = m.pmchwt(a, body, rings=4)
    p = m.wire.project(64, 192, 4, 32, m.CENTERS[case])
    tube = m.wire.solve(matrix, p, m.EPS)
    return relative(y, z), m.solve(a, z).shift, m.solve(a, y).shift, tube.shift


class WireSphere(unittest.TestCase):
    def test_wire_projection(self):
        a, _ = m.fixture("side")
        p, u, test = m.samples(a, 5)
        x = a.solve()
        xyz, moments = line_elements(a, x, 5)
        np.testing.assert_allclose(p, xyz, atol=1e-15)
        np.testing.assert_allclose((test.T @ x)[:, None] * u, moments, atol=1e-15)
        z0 = reaction(m.K, m.RADIUS, p, u, m.EPS, order=12)
        z, _ = m.mie(a, m.waves(a, degree=12, order=5))
        self.assertLess(relative(z, test @ z0 @ test.T), 1e-13)
        self.assertLess(relative(z, z.T), 1e-14)

    def test_driven_close_sphere(self):
        a, direction = m.fixture("side")
        p = m.waves(a, degree=28)
        z, slope = m.mie(a, p)
        f = m.solve(a, z)
        # Independent open-tube value at 128 modes per parity in ../mie/evidence.md.
        tube = 1.398839831 + 7.285614288j
        self.assertLess(relative(f.shift, tube), 0.0003)
        self.assertGreater(relative(f.frozen, tube), 0.03)
        b = m.budget(a, f.current, p)
        self.assertLess(relative(f.slope(slope), b.material), 1e-10)
        self.assertLess(abs(b.absorption - b.inward), 1e-10)
        self.assertLess(abs((f.shift + f.bare).real / 2 - b.absorption - b.radiation), 0.0005)
        h = 0.00001

        def shifted(step):
            line = m.move(a, step * direction)
            return m.solve(line, m.mie(line, m.waves(line, degree=28))[0]).shift

        diff = (shifted(h) - shifted(-h)) / (2 * h)
        self.assertLess(relative(diff, b.translation @ direction), 2e-6)
        unity, derivative = m.mie(a, p, eps=1.0)
        self.assertLess(np.linalg.norm(unity), 1e-12)
        self.assertGreater(np.linalg.norm(derivative), 1.0)

    def test_boundary_feedback(self):
        body = m.mesh(3)
        matrix = m.wire.bare(64, 8192)
        self.assertAlmostEqual(body.volume * 3 / (4 * np.pi * m.RADIUS**3), 1.0)
        for case in ("side", "tip"):
            with self.subTest(case=case):
                a, direction = m.fixture(case)
                z, _ = m.mie(a, m.waves(a, degree=32))
                y, c, q = m.pmchwt(a, body)
                f = m.solve(a, y)
                self.assertLess(relative(y, z), 0.003)
                self.assertLess(relative(f.shift, m.solve(a, z).shift), 0.003)
                self.assertLess(relative(y, y.T), 1e-9)
                returned = m.direct(a, body, (q @ f.current)[:, None])[:, 0]
                self.assertLess(relative(returned, y @ f.current), 1e-5)
                _, loss, residual = panel_power(a, body, f, c, q)
                self.assertGreater(loss, 0)
                self.assertLess(abs(residual), 0.0005)
                slope, diff = translated(a, body, direction, c, q, f, 0.000025)
                self.assertLess(relative(slope, diff), 2e-6)
                error, mie, panel, tube = ring_control(a, body, case, matrix)
                self.assertLess(error, 0.003)
                self.assertLess(relative(mie, tube), 0.001)
                self.assertLess(relative(panel, tube), 0.003)


if __name__ == "__main__":
    unittest.main()
