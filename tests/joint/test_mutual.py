"""Separated round-body assembly against independent direct dyadic fields."""

import unittest

import numpy as np

from necneo.solvers.joint import round
from necneo.solvers.joint.mixed import mutual
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.test_coupling import direct, samples


def ring_samples(tube, k, coeff):
    """Physical current times area on independent axial and angular grids."""
    x, w = np.polynomial.legendre.leggauss(9)
    phi = np.arange(18) * (2 * np.pi / 18)
    cs, sn = np.cos(phi), np.sin(phi)
    f = [np.ones_like(phi)]
    for harmonic in range(1, tube.m + 1):
        f.extend((np.cos(harmonic * phi), np.sin(harmonic * phi)))
    f = np.asarray(f)
    n = 2 * tube.m + 1
    v, _ = round.maps(tube, k)
    amps = (v @ coeff).reshape(tube.panels, 3 * n + 1)
    u = ((1 + x) / 2)[:, None]
    points, currents = [], []
    for i, row in enumerate(amps):
        center, tangent, e, g = tube.frame(i, u)
        radial = e * cs[:, None] + g * sn[:, None]
        hoop = g * cs[:, None] - e * sn[:, None]
        h = 1 - tube.a * (tube.curvature[i] @ np.stack((cs, sn)))
        axial = (1 - u) * (row[:n] @ f) + u * (row[n : 2 * n] @ f) + 4 * u * (1 - u) * row[-1]
        j = (h * axial)[..., None] * tangent + (row[2 * n : -1] @ f)[:, None] * hoop
        points.append(center + tube.a * radial)
        currents.append(j * w[:, None, None] * (tube.length[i] / (2 * len(phi))))
    return np.vstack(points).reshape(-1, 3), np.vstack(currents).reshape(-1, 3)


def bend():
    path = round.Path([0, 0, 0], [0, 0, 1], [1, -2, 0])
    return path.line(0.14, 1).arc(0.08, [2, 1, 0], 1).tube(0.014, m=2)


def coefficients(tube):
    x = np.arange(tube.n)
    return np.cos(x) + 1j * np.sin(1.1 * x)


def rel(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


class Mixed(unittest.TestCase):
    def test_direct_fields(self):
        k = 3.0
        shift = np.array([0.13, -0.21, 1.5])
        source = bend()
        j = coefficients(source)
        trial = ring_samples(source, k, j)
        targets = [
            round.Path([0, 0, 0], [1, -1, 1]).line(0.3, 2).tube(0.018, m=1),
            tile(),
            tetrahedron(),
        ]
        for target in targets:
            tube = isinstance(target, round.RoundTube)
            dielectric = target.n == 6 and not tube
            test = coefficients(target)
            points = ring_samples(target, k, test) if tube else samples(target, test)
            electric, magnetic = direct(points, trial, k, shift)
            matrix = mutual(target, source, k, shift, dielectric=dielectric, order=8)
            n = target.n
            np.testing.assert_allclose(test @ matrix[:n] @ j, electric, rtol=3e-7)
            if dielectric:
                np.testing.assert_allclose(test @ matrix[n:] @ j, magnetic, rtol=3e-7)
                _, reverse = direct(trial, points, k, -shift)
                np.testing.assert_allclose(j @ -matrix[n:].T @ test, -reverse, rtol=3e-7)
            if tube:
                reverse = mutual(source, target, k, -shift, order=8)
                self.assertLess(rel(matrix, reverse.T), 1e-12)

    def test_translation(self):
        k = 2.3
        source = bend()
        shift = np.array([0.12, 0.24, 0.95])
        other = round.Path([0, 0, 0], [1, -1, 1]).line(0.3, 2).tube(0.03, m=1)
        for target, dielectric in [(other, False), (tile(), False), (tetrahedron(), True)]:

            def evaluate(x, derivative=False):
                return mutual(target, source, k, x, derivative=derivative, dielectric=dielectric)

            d = evaluate(shift, True)
            step = 1e-5
            fd = np.stack(
                [(evaluate(shift + h) - evaluate(shift - h)) / (2 * step) for h in step * np.eye(3)]
            )
            self.assertLess(rel(d, fd), 1e-8)
            if dielectric:
                self.assertLess(rel(d[:, target.n :], fd[:, target.n :]), 1e-8)
            if target is other:
                reverse = mutual(source, target, k, -shift, derivative=True)
                self.assertLess(rel(d, -reverse.transpose(0, 2, 1)), 1e-12)

    def test_antiparallel_close_gap(self):
        x = round.Path([0, 0, 0], [0, 0, 1]).line(0.04, 2).tube(0.001, m=2)
        y = round.Path([0, 0, 0.04], [0, 0, -1]).line(0.04, 2).tube(0.001, m=1)
        k = 36.0
        shift = np.array([0.0022, 0, 0])
        for derivative in (False, True):
            value = mutual(x, y, k, shift, derivative=derivative)
            reverse = mutual(y, x, k, -shift, derivative=derivative)
            self.assertLess(
                rel(value, -reverse.transpose(0, 2, 1) if derivative else reverse.T), 1e-11
            )
            fine = mutual(x, y, k, shift, derivative=derivative, order=10)
            self.assertLess(rel(value, fine), 2e-7)
        h = np.array([1e-8, 0, 0])
        fd = (mutual(x, y, k, shift + h) - mutual(x, y, k, shift - h)) / (2 * h[0])
        self.assertLess(rel(value[0], fd), 1e-7)

    def test_support_and_unequal_radii(self):
        x = round.Path([0, 0, 0], [0, 0, 1]).line(14, 1).tube(0.001, m=0)
        y = round.Path([0, 0, 2], [0, 0, 1]).line(12, 1).tube(0.01, m=2)
        for d in (False, True):
            value = mutual(x, y, 0.15, [0, 0.061, 0], derivative=d)
            fine = mutual(x, y, 0.15, [0, 0.061, 0], derivative=d, order=12)
            self.assertLess(rel(value, fine), 1e-7)

    def test_invalid_cases(self):
        t = round.Path([0, 0, 0], [0, 0, 1]).line(0.01, 1).tube(0.001, m=0)
        for k, shift, other in [
            (0, [1, 2, 3], {}),
            (2, [0, 1], {}),
            (2, [1, 0, 0], dict(order=1)),
            (2, [2, 0, 0], dict(dielectric=True)),
        ]:
            with self.assertRaises(ValueError):
                mutual(t, t, k, shift, **other)
        with self.assertRaisesRegex(ValueError, "contact"):
            mutual(t, t, 2, [0, 0, 0])
