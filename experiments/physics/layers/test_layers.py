"""Independent continuum limits, discrete calculus and evidence checks."""

import csv
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

from ..volume.sphere import coefficients as homogeneous
from ..volume.vie import Cube
from ..volume.wave import plane
from .cartesian import contrast, solve, volume
from .geometry import fill
from .modes import project, quadrupole_peak
from .radial import K, RADII, coefficients, sphere


class Spherical(unittest.TestCase):
    def test_collapse_and_transparency(self):
        n, a, b = homogeneous(K * RADII[-1], 3 - 0.2j, 12)
        for electric, reference in ((True, a), (False, b)):
            v, dv = coefficients(K, RADII, (3 - 0.2j,) * 3, n, 1, electric)
            np.testing.assert_allclose(v, reference, atol=1e-13, rtol=1e-13)
            self.assertLess(abs(dv).max(), 1e-11)
        clear = sphere(eps=(1, 1, 1))
        self.assertLess(clear.scatter, 1e-24)
        self.assertLess(abs(clear.far), 1e-12)

    def test_slope_and_flux(self):
        x = sphere()
        self.assertLess(abs(x.absorb), 5e-14)
        self.assertLess(abs(sphere(order=22).slope - x.slope), 1e-13)
        h = 1e-6
        f = [sphere(radii=(0.04, 0.07 + d, 0.1)).far for d in (h, -h)]
        self.assertLess(abs((f[0] - f[1]) / (2 * h * x.slope) - 1), 1e-7)
        self.assertGreater(sphere(eps=(2, 4 - 0.2j, 6)).absorb, 0)
        self.assertTrue(840 < quadrupole_peak() < 880)

    def test_rayleigh_sign(self):
        k, a, eps = 0.02, 0.1, 2.3
        ref = sphere(k=k, radii=(a,), eps=(eps,), moving=0, order=4)
        static = k * k * a**3 * (eps - 1) / (eps + 2)
        self.assertLess(abs(ref.far / static - 1), 3e-6)


class Cells(unittest.TestCase):
    def test_one_curved_cut(self):
        # Check a single cell by integrating its chord length in each slice.
        # Summing over the grid alone could conceal local errors.
        c = Cube(24, 0.2, K)
        r = 0.07 / c.h
        x, y, z = 6, 4, 2

        def section(t):
            b2 = r**2 - t**2
            lo, hi = np.clip(np.sqrt(b2 - np.array([z + 1, z]) ** 2), y, y + 1)
            chord = quad(lambda u: np.sqrt(b2 - u**2) - z, lo, hi)[0]
            return lo - y + chord

        knots = [np.sqrt(r**2 - j**2 - v**2) for j in (y, y + 1) for v in (z, z + 1)]
        direct = quad(section, x, x + 1, points=[t for t in knots if x < t < x + 1])[0]
        f, _ = fill(c, 0.07)
        self.assertAlmostEqual(f.reshape((c.n,) * 3)[x + 12, y + 12, z + 12], direct, 12)

    def test_volume_and_shape(self):
        for n in (12, 24, 40):
            c = Cube(n, 0.2, K)
            for r in (*RADII, 0.07134):
                f, d = fill(c, r)
                self.assertLess(abs(f.sum() * c.dv / (4 * np.pi * r**3 / 3) - 1), 1e-12)
                self.assertLess(abs(d.sum() * c.dv / (4 * np.pi * r**2) - 1), 1e-12)
            h = 1e-7
            diff = (fill(c, r + h)[0] - fill(c, r - h)[0]) / (2 * h)
            self.assertLess(abs(diff - d).max() / abs(d).max(), 2e-6)

    def test_internal_only(self):
        c = Cube(12, 0.2, K)
        base, derivative = contrast(c)
        touched = fill(c, RADII[1])[1] > 0
        for rule in ("snap", "arithmetic"):
            alt, d = contrast(c, rule)
            np.testing.assert_allclose(base[~touched], alt[~touched], atol=1e-12)
            np.testing.assert_array_equal(d[~touched], derivative[~touched])
        with self.assertRaises(ValueError):
            contrast(Cube(10, 0.2, K))

    def test_reciprocity_and_projection(self):
        c = Cube(12, 0.2, K)
        u, m = solve(c)
        self.assertLess(abs(u.ext - u.scatter), 2e-9)
        # This compares two projections of the *same* discrete current.
        f = -1j * K * c.eta / (4 * np.pi) * (plane(c) * m).sum()
        self.assertLess(abs(f / u.far - 1), 1e-11)
        a = project(c, m)
        b = project(c, m, 16)
        np.testing.assert_allclose(a[:, :4], b[:, :4], atol=1e-10)
        h = 1e-5
        f = [volume(c, radii=(0.04, 0.07 + d, 0.1)).far for d in (h, -h)]
        self.assertLess(abs((f[0] - f[1]) / (2 * h * u.slope) - 1), 1e-6)


def records(file):
    with Path(__file__).with_name(file).open(newline="") as f:
        return list(csv.DictReader(f))


class Evidence(unittest.TestCase):
    def test_diagnostics(self):
        rows = records("modes.csv")
        self.assertEqual([int(r["n"]) for r in rows], [12, 24, 32, 40])
        for r in rows:
            self.assertLess(float(r["fit_rel"]), 1e-5)
            self.assertLess(float(r["rest_err_m"]), 0.12 * float(r["far_err_m"]))
            self.assertLess(float(r["balance"]), 1e-9)
        cross = records("crossings.csv")
        for left, right in zip(cross[::2], cross[1::2], strict=True):
            self.assertEqual(left["n"], right["n"])
            self.assertGreater(float(left["b2_im"]), 0)
            self.assertLess(float(right["b2_im"]), 0)
            self.assertLess(quadrupole_peak(), float(left["mhz"]))

    def test_power_and_gradients(self):
        for name in ("rules.csv", "detuned.csv"):
            for r in records(name):
                self.assertLess(float(r["balance"]), 1e-9)
                eps = (2, 4 - 0.2j, 6) if r["material"] == "loss" else (2, 4, 6)
                ref = sphere(k=K * int(r["mhz"]) / 900, eps=eps)
                slope = complex(float(r["df_re"]), float(r["df_im"]))
                self.assertAlmostEqual(
                    float(r["slope_err_pct"]), 100 * abs(slope / ref.slope - 1), places=8
                )

    def test_displaced_pair(self):
        modes = {r["n"]: r for r in records("modes.csv")}

        def value(r):
            return complex(float(r["df_re"]), float(r["df_im"]))

        for r in records("shape.csv"):
            self.assertLess(abs(value(r) / value(modes[r["n"]]) - 1), 1e-6)
            self.assertLess(float(r["rest_error"]), 0.04 * float(r["slope_error"]))
        for r in records("tight.csv"):
            if r["n"] in modes:
                self.assertLess(abs(value(r) / value(modes[r["n"]]) - 1), 1e-9)


if __name__ == "__main__":
    unittest.main()
