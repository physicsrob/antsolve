"""Static and wave interactions between disjoint circular paths."""

import unittest
from math import pi

import numpy as np

from antsolve.solvers.joint import _shell_pair, mixed, round
from antsolve.solvers.joint.types import ETA
from tests.joint.fixtures import X, Y, Z
from tests.joint.quadrature import kernel, panel


def cartesian(target, source, a, b, offset, i, j, k=0.0):
    """Sample both surface coordinates and both unit normals explicitly."""
    x, u, t = panel(target, i, a)
    y, v, s = panel(source, j, b)
    d = (x + offset)[:, None] - y
    r2 = np.einsum("ijk,ijk->ij", d, d)
    value, radial = kernel(r2, k)
    gradient = radial[..., None] * d
    slopes = [
        *gradient.transpose(2, 0, 1),
        np.einsum("ijk,ik->ij", gradient, u),
        -np.einsum("ijk,jk->ij", gradient, v),
    ]
    return np.stack([t.T @ field @ s for field in (value, *slopes)])


class ShellPair(unittest.TestCase):
    def test_wave_between_long_parallel_panels(self):
        # The radii are electrically small. Each axis spans several periods.
        x = round.Path(0 * X, X, Y + Z).line(1.1, 1).tube(0.001, m=1)
        y = round.Path(0 * X, -X, Y).line(0.85, 1).tube(0.001, m=2)
        a, b, k = 0.0015, 0.0012, 30.0
        shift = np.array([0.5, -0.75, 0.3])
        value = _shell_pair.gram(x, y, a, b, shift, k=k)
        slopes = _shell_pair.gram(x, y, a, b, shift, derivative=True, k=k)
        direct = cartesian(x, y, a, b, shift, 0, 0, k=k)
        actual = np.stack([value, *slopes])
        error = np.max(abs(actual - direct), axis=(1, 2)) / np.max(abs(direct), axis=(1, 2))
        self.assertLess(error.max(), 2e-9)

    def test_cartesian_with_bend(self):
        target = round.Path(-0.01 * X, X, 3 * Y + 4 * Z).arc(0.012, Y, 2).tube(0.001, m=2)
        source = round.Path(0 * X, Z, X - Y).line(0.015, 2).tube(0.002, m=1)
        a, b = 0.003, source.a
        shift = np.array([0.025, -0.012, 0.018])
        for k in (0.0, 16.0):
            value = _shell_pair.gram(target, source, a, b, shift, k=k)
            slopes = _shell_pair.gram(target, source, a, b, shift, derivative=True, k=k)
            self.assertEqual(value.shape, (12, 8))
            self.assertEqual(slopes.shape, (5, 12, 8))
            for out in (value, slopes):
                self.assertEqual(out.dtype, np.float64)
                self.assertTrue(out.flags.c_contiguous)
            combined = np.stack([value, *slopes])
            for i, j in ((0, 1), (1, 0)):
                direct = cartesian(target, source, a, b, shift, i, j, k=k)
                block = combined[:, 6 * i : 6 * (i + 1), 4 * j : 4 * (j + 1)]
                error = np.max(abs(block - direct), axis=(1, 2)) / np.max(abs(direct), axis=(1, 2))
                self.assertLess(error.max(), 2e-9)

    def test_close_antiparallel_sheets(self):
        length = 0.04
        b = 0.0015
        shift = 0.0031 * X
        x = round.Path(0 * Z, Z, X + Y).line(length, 1).tube(0.001, m=4)
        y = round.Path(length * Z, -Z, X - 2 * Y).line(length, 1).tube(0.001, m=1)
        # At equal axial spans integrate 1/R over both axial coordinates
        # analytically, leaving the angle grids independent of the solver quadrature.
        phi = np.arange(512) * (2 * pi / 512)
        u = np.cos(phi[:, None]) * x.e1 + np.sin(phi[:, None]) * x.e2
        v = np.cos(phi[:, None]) * y.e1 + np.sin(phi[:, None]) * y.e2
        d = shift + b * (u[:, None] - v)
        h = np.linalg.norm(d, axis=2)
        distance = np.hypot(length, h)
        value = (length * np.arcsinh(length / h) - distance + h) / (2 * pi)
        # d(value)/dh = -(distance-h)/(2 pi h)
        grad = d * ((h - distance) / (2 * pi * h**2))[..., None]
        fields = [value, *grad.transpose(2, 0, 1)]
        fields += [np.einsum("ijk,ik->ij", grad, u), -np.einsum("ijk,jk->ij", grad, v)]
        modes = [np.ones_like(phi)]
        for i in range(1, x.m + 1):
            modes.extend((np.cos(i * phi), np.sin(i * phi)))
        test = np.stack(modes) / len(phi)
        expected = np.stack([test @ field @ test[:3].T for field in fields])

        def evaluate(t, s, offset, order):
            g = _shell_pair.gram(t, s, b, b, offset, order=order)
            slopes = _shell_pair.gram(t, s, b, b, offset, order=order, derivative=True)
            return np.stack([g, *slopes])

        actual = evaluate(x, y, shift, 8)
        reverse = evaluate(y, x, -shift, 8)[[0, 1, 2, 3, 5, 4]].transpose(0, 2, 1)
        reverse[1:4] *= -1
        np.testing.assert_allclose(actual, reverse, atol=2e-12, rtol=2e-11)
        fine = evaluate(x, y, shift, 10)
        # Include the linear mean when setting each plane's scale. For
        # example, the constant-axial block of the z derivative vanishes.
        scale = np.max(abs(fine), axis=(1, 2))
        for error in (actual[:, :-1, :-1] - expected, actual - fine):
            self.assertLess(np.max(np.max(abs(error), axis=(1, 2)) / scale), 1e-10)

    def test_shape_derivatives(self):
        x = round.Path(0 * X, X).line(0.017, 2, grading=1.6).tube(0.001, m=0)
        y = round.Path(0 * X, X, Y + 0.2 * Z).line(0.021, 2).tube(0.001, m=2)
        args = np.array([0.002, -0.003, 0.004, 0.0015, 0.0011])

        def gram(point, k, derivative=False):
            return _shell_pair.gram(x, y, *point[3:], point[:3], derivative=derivative, k=k)

        step = 1e-8
        for k in (0.0, 30.0):
            slopes = gram(args, k, derivative=True)
            for direction, slope in zip(step * np.eye(5), slopes, strict=True):
                fd = (gram(args + direction, k) - gram(args - direction, k)) / (2 * step)
                self.assertLess(np.max(abs(slope - fd)), 2e-8 * np.max(abs(slope)))

    def test_static_limit_of_bare_mutual(self):
        x = round.Path(0 * X, X).line(0.025, 2).tube(0.001, m=2)
        y = round.Path(0 * X, X + Y).line(0.021, 2).tube(0.002, m=1)
        shift = np.array([0.006, -0.005, 0.019])
        k = 1e-5
        # Use the bubble and mean through-currents, for which k D(k)
        # equals the frequency-independent divergence. The vector term
        # in the scaled impedance is then O(k²).
        sx = np.r_[0, x.n - 2, x.n - 1]
        sy = np.r_[0, y.n - 2, y.n - 1]
        dx = round.maps(x, 1)[1][:, sx]
        dy = round.maps(y, 1)[1][:, sy]
        for derivative in (False, True):
            bare = mixed.mutual(x, y, k, shift, order=8, derivative=derivative)
            g = _shell_pair.gram(x, y, x.a, y.a, shift, derivative=derivative, k=0.0)
            reference = dx.T @ (g[:3] if derivative else g) @ dy
            scaled = -k / ETA * bare.imag[..., sx, :][..., sy]
            np.testing.assert_allclose(scaled, reference, rtol=2e-9, atol=1e-11)

    def test_validation(self):
        x = round.Path(0 * X, X).arc(0.01, Y, 1).tube(0.001, m=1)
        y = round.Path(0 * X, X).line(0.01, 1).tube(0.001, m=0)
        for radius in (0, np.inf, np.nan, True, 0.01):
            with self.assertRaises(ValueError):
                _shell_pair.gram(x, y, radius, y.a, Z)
        for shift in ([0.0, 1.0], [np.inf, 0.0, 1.0]):
            with self.assertRaises(ValueError):
                _shell_pair.gram(x, y, x.a, y.a, shift)
        for k in (-1, [1.0], 1j, True, np.inf, np.nan):
            with self.assertRaises(ValueError):
                _shell_pair.gram(x, y, x.a, y.a, Z, k=k)
        with self.assertRaises(TypeError):
            _shell_pair.gram(x, y, x.a, y.a, Z, derivative=1)
        with self.assertRaises(ValueError):
            _shell_pair.gram(x, y, x.a, y.a, Z, order=1)
        with self.assertRaises(ArithmeticError):
            _shell_pair.gram(y, y, y.a, y.a, 0 * Z)
