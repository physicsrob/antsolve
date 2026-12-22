"""Independent end-face cubature, including shape and translation slopes."""

from math import pi
from unittest import TestCase

import numpy as np

from antsolve.solvers.joint import _cap_pair, round

X, Y, Z = np.eye(3)


def radial():
    """Gauss points in fixed subintervals and the seven weighted charges."""
    nodes, weights = np.polynomial.legendre.leggauss(16)
    edges = np.array([0, 0.03, 0.14, 0.5, 0.86, 0.97, 1])
    width = np.diff(edges)
    t = (edges[:-1, None] + width[:, None] * (1 + nodes) / 2).ravel()
    w = (width[:, None] * weights / 2).ravel()
    modes = [np.ones_like(t)]
    for c in (0, 2, -3, 12, 64, -20):
        h = 1 - min(0, c)
        modes.append((h * (1 - 2 * t) - c * t) / (h + c * t) ** 3)
    return t, w[:, None] * np.stack(modes, axis=1)


def points(tube, b, end):
    center, _, e, f = tube.frame(-end, end)
    t, shapes = radial()
    phi = np.arange(16) * (2 * pi / 16)
    normal = np.cos(phi[:, None]) * e + np.sin(phi[:, None]) * f
    radius = tube.a + (b - tube.a) * t
    x = center + radius[:, None, None] * normal
    velocity = t[:, None, None] * normal
    weights = tube.a * np.repeat(shapes, len(phi), axis=0) / len(phi)
    return x.reshape(-1, 3), velocity.reshape(-1, 3), weights


def direct(tube, other, b, s, offset, k, i, j):
    """Use both angles and both radial coordinates explicitly."""
    x, u, test = points(tube, b, i)
    y, v, trial = points(other, s, j)
    result = np.zeros((6, 7, 7))
    for start in range(0, len(x), 64):
        rows = slice(start, start + 64)
        d = x[rows, None] + offset - y
        r = np.linalg.norm(d, axis=2)
        phase = k * r
        g = np.cos(phase) / (4 * pi * r)
        gradient = -((g + k * np.sin(phase) / (4 * pi)) / r**2)[..., None] * d
        fields = [
            g,
            *gradient.transpose(2, 0, 1),
            np.einsum("ijk,ik->ij", gradient, u[rows]),
            -np.einsum("ijk,jk->ij", gradient, v),
        ]
        result += test[rows].T @ np.stack(fields) @ trial
    return result


class CapPair(TestCase):
    def test_skew_and_curved(self):
        target = round.Path(0 * X, X, Y + Z).arc(0.009, Y, 2).tube(0.001, m=2)
        source = round.Path(0 * X, Z).line(0.011, 1).tube(0.0012, m=1)
        b, s = 0.0016, 0.0018
        for offset, k, i, j in [
            (np.array([0.014, -0.005, 0.017]), 0.0, 1, 0),
            (np.array([0.013, -0.004, 0.016]), 20.0, 0, 1),
            (np.array([0.025, -0.018, 0.048]), 25.0, 1, 1),
        ]:
            args = (target, source, b, s, offset)
            value = _cap_pair.gram(*args, k=k)
            slopes = _cap_pair.gram(*args, derivative=True, k=k)
            self.assertEqual(value.shape, (14, 14))
            self.assertEqual(slopes.shape, (5, 14, 14))
            for out in (value, slopes):
                self.assertEqual(out.dtype, np.float64)
                self.assertTrue(out.flags.c_contiguous)
            block = np.stack([value, *slopes])[:, i * 7 : i * 7 + 7, j * 7 : j * 7 + 7]
            expected = direct(*args, k, i, j)
            error = np.max(abs(block - expected), axis=(1, 2)) / np.max(abs(expected), axis=(1, 2))
            self.assertLess(error.max(), 2e-9)

        local = (target, target, b, b, 0 * X)
        value = _cap_pair.gram(*local, local=True, k=21)
        slope = _cap_pair.gram(*local, local=True, k=21, derivative=True)
        expected = direct(*local, 21, 0, 1)
        self.assertEqual(value.shape, (7, 7))
        self.assertEqual(slope.shape, (7, 7))
        for actual, ref in [(value, expected[0]), (slope, expected[4] + expected[5])]:
            self.assertLess(np.max(abs(actual - ref)), 2e-9 * np.max(abs(ref)))

    def test_facing_caps(self):
        # Integrate the relative angle directly across a short gap and
        # on a long tube at the smallest supported relative thickness.
        for b, length, k in ((0.0015, 0.0001, 26), (0.0010001, 0.05, 35)):
            with self.subTest(b=b):
                self._check_facing_caps(0.001, b, length, k)

    def _check_facing_caps(self, a, b, length, k):
        tube = round.Path(0 * Z, Z).line(length, 1).tube(a, m=0)
        t, w = radial()
        u, v = t[:, None], t[None, :]
        r, s = a + (b - a) * u, a + (b - a) * v
        nodes, weights = np.polynomial.legendre.leggauss(112)
        expected = np.zeros((2, 7, 7))
        for angle, weight in zip(nodes, weights, strict=True):
            h = 4 * np.sin((1 + angle) * pi / 4) ** 2
            d = np.sqrt(length**2 + (r - s) ** 2 + h * r * s)
            velocity = ((r - s) * (u - v) + h * (s * u + r * v) / 2) / d
            g = np.cos(k * d) / d
            dg = -(g + k * np.sin(k * d)) * velocity / d
            expected += (weight * a**2 / (8 * pi)) * (w.T @ np.stack([g, dg]) @ w)
        for i, derivative in enumerate((False, True)):
            actual = _cap_pair.gram(tube, tube, b, b, 0 * X, local=True, k=k, derivative=derivative)
            self.assertLess(np.max(abs(actual - expected[i])), 2e-9 * np.max(abs(expected[i])))

    def test_rim_facing_annulus_interior(self):
        # The source plane is perpendicular to the target end. The nearest
        # source point projects inside the target annulus at radius 1.34 a.
        x = round.Path(0 * X, Z).line(0.02, 1).tube(0.001)
        y = round.Path(0 * X, Y).line(0.015, 1).tube(0.0012)
        b = 0.0015
        offset = 0.00151 * Z - 0.00134 * Y
        forward = _cap_pair.gram(x, y, b, b, offset, derivative=True, k=30)
        reverse = _cap_pair.gram(y, x, b, b, -offset, derivative=True, k=30, order=10)
        reverse = reverse[[0, 1, 2, 4, 3]].transpose(0, 2, 1)
        reverse[:3] *= -1
        self.assertLess(np.max(abs(forward - reverse)), 2e-9 * np.max(abs(forward)))

    def test_close_reciprocity_and_directional_derivative(self):
        x = round.Path(0 * X, Z, X + Y).line(0.01, 2).tube(0.001)
        y = round.Path(0 * X, Z).line(0.014, 1).tube(0.0012)
        p = np.array([0.00248, -0.00186, 0.0002, 0.0015, 0.0015])

        def gram(point, derivative=False):
            return _cap_pair.gram(x, y, *point[3:], point[:3], k=18, derivative=derivative)

        slopes = gram(p, True)
        reverse = _cap_pair.gram(y, x, p[4], p[3], -p[:3], k=18, derivative=True)
        reverse = reverse[[0, 1, 2, 4, 3]].transpose(0, 2, 1)
        reverse[:3] *= -1
        self.assertLess(np.max(abs(slopes - reverse)), 2e-9 * np.max(abs(slopes)))
        direction = np.array([0.2, -0.3, 0.4, -0.1, 0.3])
        h = 2e-8
        fd = (gram(p + h * direction) - gram(p - h * direction)) / (2 * h)
        analytic = np.einsum("i,ijk->jk", direction, slopes)
        self.assertLess(np.max(abs(analytic - fd)), 3e-8 * np.max(abs(analytic)))

    def test_validation(self):
        x = round.Path(0 * X, X).line(1, 1).tube(0.001)
        b = 0.0015
        for args in ((x, x, x.a, b, Z), (x, x, b, np.inf, Z), (x, x, b, b, np.zeros(2))):
            with self.assertRaises(ValueError):
                _cap_pair.gram(*args)
        for options in (dict(k=-1), dict(k=float("nan")), dict(order=21), dict(local=True)):
            with self.assertRaises(ValueError):
                _cap_pair.gram(x, x, b, b, Z, **options)
        with self.assertRaises(ValueError):
            _cap_pair.gram(x, x, b, 2 * b, 0 * Z, local=True)
        with self.assertRaises(TypeError):
            _cap_pair.gram(x, x, b, b, Z, derivative=1)
        with self.assertRaises(ArithmeticError):
            _cap_pair.gram(x, x, b, b, 0 * Z)
