"""Controls for scalar interactions of a uniformly oriented annular end."""

import unittest
from math import pi

import numpy as np
import torch

from antsolve.solvers.joint._cap_self import gram


def disk_pair(a, b, k):
    """Integrate radial separation against the overlap of two disks, a <= b.

    The slope is a partial in the second radius. It integrates the length
    of the arc of the second disk intercepted by the first.
    """
    # Full overlap up to b-a, lens from b-a to b+a. Cluster at both tangencies.
    t, w = np.polynomial.legendre.leggauss(64)
    angle = (1 + t) * pi / 2
    w *= a * np.sin(angle) * pi / 2
    r = b - a * np.cos(angle)
    y = np.sqrt(((a + b) ** 2 - r**2) * (r**2 - (b - a) ** 2))
    alpha = np.arctan2(y, r**2 + (a - b) * (a + b))
    beta = np.arctan2(y, r**2 + (b - a) * (b + a))
    lens = a**2 * alpha + b**2 * beta - y / 2
    weights = w * np.cos(k * r)
    full = pi * a**2 * (b - a) * np.sinc(k * (b - a) / pi)
    return np.array([full + weights @ lens, weights @ (2 * b * beta)]) / (8 * pi**2)


class CapSelf(unittest.TestCase):
    def test_static_rows(self):
        """Project a uniform annulus potential onto all seven profiles, a=1."""
        b = 1.85 / 0.315
        x, w = np.polynomial.legendre.leggauss(64)
        x, w = (1 + x) / 2, w / 2
        left = x**4 / 2
        t = np.r_[left, 1 - left]
        r = 1 + (b - 1) * t
        # Starting at r, integrate the length of rays inside the outer
        # disk. Subtract the intercepted chord of the inner disk, with
        # sin(ray angle) = sin(phi)/r over its visible angular extent.
        phi = (1 - x**2) * pi / 2
        u = np.sin(phi) ** 2
        outer = np.sqrt(b**2 - np.outer(r**2, u))
        inner = np.cos(phi) ** 2 / np.sqrt(r[:, None] ** 2 - u)
        potential = (outer - inner) @ (w * pi * x) / (2 * pi**2)
        measure = np.tile(2 * x**3 * w, 2)
        basis = [np.ones_like(t)]
        for c in (0, 2, -3, 12, 64, -20):
            h = 1 - min(0, c)
            basis.append((h * (1 - 2 * t) - c * t) / (h + c * t) ** 3)
        expected = np.array(basis) @ (measure * potential)
        actual = gram(1, b)[:, :2] @ ((b - 1) * np.array([1 + b, 1 - b]) / 2)
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-14)

    def test_uniform_area(self):
        for a, b in ((1.0, 1.05), (0.001, 0.0015), (0.315, 1.85)):
            for k in (0, 0.05 / b, 0.45 / b):
                # Convert a dt to r dr, including both b-dependent coefficients.
                v = (b - a) * np.array([a + b, a - b]) / (2 * a)
                dv = np.array([b, a - b]) / a
                m = gram(a, b, k=k)[:2, :2]
                dm = gram(a, b, k=k, derivative=True)[:2, :2]
                aa, _ = disk_pair(a, a, k)
                bb, dbb = disk_pair(b, b, k)
                ab, dab = disk_pair(a, b, k)
                value = v @ m @ v
                slope = v @ dm @ v + 2 * dv @ m @ v
                np.testing.assert_allclose(value, aa + bb - 2 * ab, rtol=2e-11)
                np.testing.assert_allclose(slope, 2 * (dbb - dab), rtol=2e-11)

    def test_all_profiles(self):
        for b in (1.0001, 1.5, 1.85 / 0.315, 100.0):
            k = 0.05 / b
            g = gram(1, b, k=k)
            scale = np.sqrt(np.outer(g.diagonal(), g.diagonal()))
            self.assertTrue(np.linalg.eigvalsh(g)[0] > 0)
            slope = gram(1, b, k=k, derivative=True)
            for derivative, value in ((False, g), (True, slope)):
                self.assertEqual(value.shape, (7, 7))
                self.assertEqual(value.dtype, np.float64)
                np.testing.assert_array_equal(value, value.T)
                fine = gram(1, b, k=k, derivative=derivative, order=20)
                units = b - 1 if derivative else 1
                self.assertLess(np.max(abs(value - fine) * units / scale), 1e-10)
            step = 0.0002 * (b - 1)
            left, right = (gram(1, b + s * step, k=k) for s in (-1, 1))
            fd = (right - left) / (2 * step)
            self.assertLess(np.max(abs(fd - slope) * (b - 1) / scale), 5e-8)

    def test_thin_limit(self):
        # For h=b-1 -> 0 the kernel is log(8/(h |t-u|)) / (4 pi^2).
        # Its constant and linear moments follow by integration along t-u.
        b = 1 + 1e-10
        actual = 4 * pi**2 * gram(1, b)[:2, :2]
        expected = np.diag([np.log(8 / (b - 1)) + 1.5, 0.25])
        np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-9)

    def test_validation(self):
        for b in (1, 0, np.inf, np.nan, True, [2], torch.tensor(2.0, requires_grad=True)):
            with self.assertRaises(ValueError):
                gram(1, b)
        for k in (-1, np.inf, np.nan, 0.26, True):
            with self.assertRaises(ValueError):
                gram(1, 2, k=k)
        for order in (3, 4.5, 21):
            with self.assertRaises(ValueError):
                gram(1, 2, order=order)
        with self.assertRaises(TypeError):
            gram(1, 2, derivative=1)
