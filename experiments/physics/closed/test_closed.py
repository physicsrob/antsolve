"""Focused PEC sphere checks, independent of the saved data unless specified."""

import csv
from pathlib import Path
import unittest

import numpy as np

from .sphere import ETA, cavity, locate, mie, observe


class Reference(unittest.TestCase):
    def test_sphere(self):
        self.assertAlmostEqual(cavity(), 2.74370726999227, places=12)
        self.assertAlmostEqual(mie(1.0e-4)[0] / 1.0e-16, 10 / 3, places=6)
        for x in (cavity(), 2.744, 2.9):
            q, forward, back = mie(x)
            self.assertAlmostEqual(q, -4 * forward.imag / x, places=13)
            np.testing.assert_allclose((q, forward, back), mie(x, nmax=28), atol=1e-13, rtol=0)


class Live(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p, cls.width = locate(2)

    def test_reciprocal_center(self):
        m = self.p.body
        rng = np.random.default_rng(440)
        u = rng.standard_normal(m.n) + 1j * rng.standard_normal(m.n)
        e, h = m.fields(np.r_[u, np.zeros_like(u)], np.zeros((1, 3)))
        np.testing.assert_allclose(self.p.center @ u, -e[0], atol=1e-10, rtol=1e-12)
        np.testing.assert_allclose(self.p.center_h @ u, -ETA * h[0], atol=1e-10, rtol=1e-12)

    def test_magnetic_trace(self):
        from .trace import check

        rng = np.random.default_rng(33)
        n = self.p.body.n
        u = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        bias = check(self.p, u, 1.0e-7)
        self.assertLess(bias, 1.0e-3)

    def test_resonance(self):
        self.assertLess(abs(self.p.modal().imag), 1.0e-10)
        self.assertTrue(1.0e-6 < self.width < 4.0e-6)
        r = observe(self.p, 0)
        self.assertLess(r["solve_resid"], 1e-10)
        self.assertLess(r["optical_rel"], 1e-5)
        self.assertGreater(r["back_error"], 0.5)
        self.assertGreater(r["center"], 100)
        self.assertGreater(r["cond1_est"], 1.0e6)

    def test_two_controls(self):
        for weight in (1, "combined"):
            r = observe(self.p, weight)
            self.assertLess(r["cond1_est"], 100)
            self.assertLess(r["center"], 0.01)
            self.assertLess(r["back_error"], 0.15)


class Saved(unittest.TestCase):
    def test_control_tables(self):
        with Path(__file__).with_name("slopes.csv").open(newline="") as f:
            slopes = list(csv.DictReader(f))
        self.assertEqual(len(slopes), 12)
        for r in slopes:
            slope = complex(float(r["real"]), float(r["imag"]))
            exact = complex(float(r["exact_re"]), float(r["exact_im"]))
            self.assertAlmostEqual(abs(slope / exact - 1), float(r["relative_error"]))
            self.assertLess(exact.real, 0)
            if r["method"] == "center":
                self.assertLess(abs(slope / exact - 1), 0.01)
            else:
                self.assertGreater(slope.real, 0)
        with Path(__file__).with_name("second.csv").open(newline="") as f:
            modes = {r["method"]: r for r in csv.DictReader(f) if r["triangles"] == "180"}
        self.assertLess(float(modes["center"]["center"]), 0.001)
        self.assertGreater(float(modes["center"]["probe_E"]), 1000)
        self.assertLess(float(modes["center_H"]["probe_E"]), 0.01)

    def test_three_meshes(self):
        with Path(__file__).with_name("sphere.csv").open(newline="") as f:
            rows = [
                r for r in csv.DictReader(f) if r["variant"] == "base" and r["sample"] == "peak"
            ]

        def series(method, key):
            return np.array([float(r[key]) for r in rows if r["method"] == method])

        self.assertEqual(list(series("electric", "triangles")), [80, 180, 320])
        self.assertTrue(np.all(np.diff(series("electric", "width")) < 0))
        self.assertTrue(np.all(series("electric", "back_error") > 0.5))
        self.assertTrue(np.all(series("center", "back_error") < 0.06))
        self.assertTrue(np.all(series("combined", "cond1_est") < 100))


if __name__ == "__main__":
    unittest.main()
