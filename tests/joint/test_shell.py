"""Static and wave interactions on two nested open tube surfaces."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import _shell, round


X, Y, Z = np.eye(3)


def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (1 + x) / 2, w / 2


def straight(r, s, length, m, dr=0, ds=0):
    """One panel, integrating the axial coordinates first at fixed chord h.

    At separation z >= 0 the overlaps of the constant and linear functions
    with themselves are L-z and L/3-z+2z³/(3L²). Their mutual overlap
    cancels on including the negative separations.
    """
    t, w = gauss(160)
    phi = pi * t**6
    w *= 6 * t**5 / (4 * pi)
    angular = 2 * np.sin(phi / 2) ** 2
    h = np.sqrt((r - s) ** 2 + 2 * r * s * angular)
    d = np.hypot(h, length)
    # Integrals of z^n / sqrt(h² + z²) for n=0,1,3, or their slopes.
    f0 = np.arcsinh(length / h)
    f1 = length**2 / (d + h)
    f3 = f1**2 * (d + 2 * h) / 3
    if dr or ds:
        dh = ((r - s) * (dr - ds) + (r * ds + s * dr) * angular) / h
        f0 = -length / (d * h) * dh
        f3 = -h * f1**2 / d * dh
        f1 = -f1 / d * dh
    constant = 2 * w * (length * f0 - f1)
    linear = 2 * w * (length * f0 / 3 - f1 + 2 * f3 / (3 * length**2))
    diagonal = [constant.sum()]
    for j in range(1, m + 1):
        diagonal.extend([0.5 * (constant @ np.cos(j * phi))] * 2)
    return np.diag([*diagonal, linear.sum()])


def panel(tube, i, radius):
    """Tensor grid in physical arclength and azimuth with explicit normals."""
    u, w = gauss(24)
    phi = 2 * pi * np.arange(32) / 32
    center, _, e, f = tube.frame(i, u)
    normal = e[:, None] * np.cos(phi[:, None]) + f[:, None] * np.sin(phi[:, None])
    points = center[:, None] + radius * normal
    basis = np.ones((len(u), len(phi), 2 * tube.m + 2))
    for m in range(1, tube.m + 1):
        basis[:, :, 2 * m - 1] = np.cos(m * phi)
        basis[:, :, 2 * m] = np.sin(m * phi)
    basis[:, :, -1] = 1 - 2 * u[:, None]
    weights = w[:, None, None] * (tube.length[i] / len(phi)) * basis
    return points.reshape(-1, 3), normal.reshape(-1, 3), weights.reshape(-1, basis.shape[-1])


def kernel(r2, k):
    """Real parts of the outgoing Green function and its gradient coefficient."""
    r = np.sqrt(r2)
    phase = -1j * k * r
    value = np.exp(phase) / (4 * pi * r)
    return value.real, ((phase - 1) * value / r2).real


def direct(tube, b, i, j, outer_i, outer_j, k):
    """Four-dimensional Cartesian control for separated pairs of panels."""
    x, u, a = panel(tube, i, b if outer_i else tube.a)
    y, v, c = panel(tube, j, b if outer_j else tube.a)
    delta = x[:, None] - y
    velocity = outer_i * u[:, None] - outer_j * v
    r2 = np.einsum("ijk,ijk->ij", delta, delta)
    g, gradient = kernel(r2, k)
    slope = gradient * np.einsum("ijk,ijk->ij", delta, velocity)
    return a.T @ g @ c, a.T @ slope @ c


class Shell(unittest.TestCase):
    def test_wave_on_long_straight_panel(self):
        # At fixed relative angle integrate the axial overlap as a function
        # of separation. Subtract the static term to remove the singularity.
        a, b, length, k = 0.001, 0.0015, 0.8, 30.0
        tube = round.Path(0 * X, X).line(length, 1).tube(a, m=1)
        t, w = gauss(96)
        u = t[:, None] ** 4
        phi = pi * t**4
        angular = 2 * np.sin(phi / 2) ** 2
        weight = np.outer(4 * t**3 * w, 4 * t**3 * w) * (2 * length**2)
        for derivative in (False, True):
            wave = _shell.gram(tube, b, k=k, order=12, derivative=derivative)
            static = _shell.gram(tube, b, k=0.0, order=12, derivative=derivative)
            change = wave - static
            for i, j in ((0, 0), (0, 1), (1, 1)):
                r, s = (b if i else a), (b if j else a)
                d2 = (length * u) ** 2 + (r - s) ** 2 + 2 * r * s * angular
                distance = np.sqrt(d2)
                z = k * distance
                numerator = -2 * np.sin(z / 2) ** 2
                if derivative:
                    radial = (r - s) * (i - j) + (r * j + s * i) * angular
                    numerator = -(numerator + z * np.sin(z)) * radial / d2
                field = weight * numerator / (4 * pi * distance)
                mean = field * (1 - u)
                harmonic = np.sum(mean * np.cos(phi)) / 2
                linear = np.sum(field * (1 / 3 - u + 2 * u**3 / 3))
                expected = np.diag([mean.sum(), harmonic, harmonic, linear])
                block = change[4 * i : 4 * i + 4, 4 * j : 4 * j + 4]
                np.testing.assert_allclose(block, expected, rtol=1e-8, atol=2e-11)

    def test_straight_panel_chords(self):
        a = 0.001
        for m, ratio, aspect in [(0, 1.5, 1e-4), (1, 3.0, 1600), (2, 1.05, 1), (9, 1.5, 3)]:
            b, length = ratio * a, aspect * a
            tube = round.Path(-length * X, X).line(length, 1).tube(a, m=m)
            g = _shell.gram(tube, b)
            slope = _shell.gram(tube, b, derivative=True)
            for out in (g, slope):
                self.assertEqual(out.dtype, np.float64)
                self.assertTrue(out.flags.c_contiguous)
                np.testing.assert_array_equal(out, out.T)
            n = 2 * m + 2
            np.testing.assert_array_equal(slope[:n, :n], 0)
            scale = np.sqrt(np.outer(g.diagonal(), g.diagonal()))
            for x, y in ((0, 0), (0, 1), (1, 1)):
                with self.subTest(m=m, x=x, y=y):
                    r, s = (b if x else a), (b if y else a)
                    block = np.s_[x * n : (x + 1) * n, y * n : (y + 1) * n]
                    ref = straight(r, s, length, m)
                    self.assertLess(np.max(abs(g[block] - ref) / scale[block]), 4e-9)
                    if x or y:
                        ref = straight(r, s, length, m, x, y)
                        self.assertLess(np.max(abs(slope[block] - ref) * b / scale[block]), 2e-8)

    def test_opposing_charges_on_thin_layers(self):
        # Opposite charges almost cancel as b approaches a. Measure the
        # remaining energy itself, including its variation with thickness.
        a, length, m = 0.001, 0.003, 2
        tube = round.Path(0 * X, X).line(length, 1).tube(a, m=m)
        identity = np.eye(2 * m + 2)
        opposite = np.vstack((identity, -identity))
        aa = straight(a, a, length, m)
        for ratio in (1.01, 1.001, 1.0001):
            b = a * ratio
            energy = aa + straight(b, b, length, m) - 2 * straight(a, b, length, m)
            slope = straight(b, b, length, m, 1, 1) - 2 * straight(a, b, length, m, 0, 1)
            for derivative, expected in ((False, energy), (True, slope)):
                scale = np.sqrt(np.outer(expected.diagonal(), expected.diagonal()))
                for order, bound in ((8, 1e-5), (12, 1e-7)):
                    with self.subTest(ratio=ratio, derivative=derivative, order=order):
                        g = _shell.gram(tube, b, order=order, derivative=derivative)
                        actual = opposite.T @ g @ opposite
                        self.assertLess(np.max(abs(actual - expected) / scale), bound)

    def test_graded_tip_restriction(self):
        lengths = np.array([1e-7, 0.0004, 0.003, 1.6])
        a, b, m = 0.001, 0.00105, 2
        path = round.Path(3 * Y, X)
        for length in lengths:
            path.line(length, 1)
        fine = path.tube(a, m=m)
        coarse = round.Path(3 * Y, X).line(lengths.sum(), 1).tube(a, m=m)
        n = 2 * m + 2
        # Restrict the single panel's linear mean to each smaller panel.
        transfer = np.tile(np.eye(n), (len(lengths), 1))
        transfer[::n, -1] = 1 - (2 * lengths.cumsum() - lengths) / lengths.sum()
        transfer[n - 1 :: n, -1] = lengths / lengths.sum()
        transfer = np.kron(np.eye(2), transfer)
        for derivative in (False, True):
            full = _shell.gram(coarse, b, derivative=derivative)
            parts = _shell.gram(fine, b, derivative=derivative)
            error = abs(full - transfer.T @ parts @ transfer)
            self.assertLess(error.max() / abs(full).max(), 1e-9)

    def test_join_parallel_return_and_radius_slope(self):
        # Each straight points in the opposite direction from the other.
        # The radial directions rotate through two quarter circles.
        b = 0.003
        tube = (
            round.Path(-0.003 * X, X, 3 * Y + 4 * Z)
            .line(0.003, 1)
            .arc(0.01, Y, 1)
            .arc(0.01, -X, 1)
            .line(0.004, 1)
            .tube(0.001, m=1)
        )
        p = 2 * tube.m + 2
        for k in (0.0, 16.0):
            g = _shell.gram(tube, b, k=k)
            slope = _shell.gram(tube, b, derivative=True, k=k)
            if k == 0:
                self.assertGreater(np.linalg.eigvalsh(g)[0], 0)
            for out in (g, slope):
                np.testing.assert_array_equal(out, out.T)
            scale = np.sqrt(np.outer(g.diagonal(), g.diagonal()))
            for i, j, x, y in [(0, 1, 0, 1), (0, 1, 1, 0), (0, 3, 1, 1)]:
                start, end = (i + x * tube.panels) * p, (j + y * tube.panels) * p
                block = np.s_[start : start + p, end : end + p]
                ref, dr = direct(tube, b, i, j, x, y, k)
                self.assertLess(np.max(abs(g[block] - ref) / scale[block]), 1e-9)
                self.assertLess(np.max(abs(slope[block] - dr) * b / scale[block]), 1e-8)
            step = b * 1e-5
            fd = (_shell.gram(tube, b + step, k=k) - _shell.gram(tube, b - step, k=k)) / (2 * step)
            self.assertLess(np.max(abs(slope - fd) * b / scale), 1e-8)

    def test_arc_refinement(self):
        tube = round.Path(-Y, X, Y + Z).arc(0.005, Y, 1).tube(0.001, m=2)
        b = 0.00105
        for derivative in (False, True):
            values = [_shell.gram(tube, b, order=k, derivative=derivative) for k in (6, 10, 16)]
            low, mid, high = values
            error = abs(mid - high).max()
            self.assertLess(error, 2e-9 * abs(high).max())
            self.assertLess(error, 0.01 * abs(low - high).max())

    def test_validation(self):
        tube = round.Path(X, Y).arc(0.005, Z, 1).tube(0.001)
        for b in (0.0009, tube.a, np.inf, np.nan, True, torch.tensor(0.002, requires_grad=True)):
            with self.assertRaises(ValueError):
                _shell.gram(tube, b)
        with self.assertRaisesRegex(ValueError, "bend radius"):
            _shell.gram(tube, 0.005)
        with self.assertRaises(TypeError):
            _shell.gram(tube, 0.002, derivative=1)
        for order in (3, 4.5, 21):
            with self.assertRaises(ValueError):
                _shell.gram(tube, 0.002, order=order)
        for k in (-1, [1.0], 1j, True, np.inf, np.nan, torch.tensor(1.0, requires_grad=True)):
            with self.assertRaises(ValueError):
                _shell.gram(tube, 0.002, k=k)
        with self.assertRaises(ValueError):
            _shell.gram(replace(tube, m=10), 0.002)
