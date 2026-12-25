"""Separated round-body assembly against independent direct dyadic fields."""

import unittest

import numpy as np

from antsolve.solvers.joint import round
from antsolve.solvers.joint.mixed import mutual
from antsolve.solvers.joint.types import ETA
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.quadrature import direct, samples


def ring_samples(tube, k, coeff, *, angles=18):
    """Physical current times area on independent axial and angular grids."""
    x, w = np.polynomial.legendre.leggauss(9)
    phi = np.arange(angles) * (2 * np.pi / angles)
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
        skew = round.Path([0, 0, 0], [1, -1, 1]).line(0.3, 2).tube(0.018, m=1)
        for target, dielectric in [(skew, False), (tile(), False), (tetrahedron(), True)]:
            tube = isinstance(target, round.RoundTube)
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

    def test_straight_overlap(self):
        k = 4.0
        shift = np.array([0.16, -0.09, 0.01])
        source = round.Path([0, 0, 0], [0, 0, 1]).line(0.1, 2).tube(0.014, m=2)
        j = coefficients(source)
        trial = ring_samples(source, k, j)
        for sign in (1, -1):
            start = [0, 0, 0.0625 * (1 - sign)]
            target = round.Path(start, [0, 0, sign]).line(0.125, 2).tube(0.01, m=1)
            test = coefficients(target)
            points = ring_samples(target, k, test)
            electric, _ = direct(points, trial, k, shift)
            reverse, _ = direct(trial, points, k, -shift)
            a = mutual(target, source, k, shift)
            b = mutual(source, target, k, -shift)
            np.testing.assert_allclose(test @ a @ j, electric, rtol=1e-8)
            np.testing.assert_allclose(j @ b @ test, reverse, rtol=1e-8)
            self.assertLess(rel(a, b.T), 1e-12)

    def test_tube_end_facing_a_boom(self):
        # Bounding balls overlap, but the mast end clears the boom by 7 mm.
        boom = round.Path([-0.002, 0, 0], [1, 0, 0], [0, 1, 1]).line(0.004, 1).tube(0.006, m=1)
        mast = round.Path([0, 0, -0.013], [0, 0, -1], [0, 1, 0]).line(0.003, 1).tube(0.008, m=1)
        k, shift = 9.117, np.zeros(3)
        test, j = coefficients(boom), coefficients(mast)
        x = ring_samples(boom, k, test, angles=40)
        y = ring_samples(mast, k, j, angles=40)
        expected = direct(x, y, k, shift)[0]
        matrix = mutual(boom, mast, k, shift)
        np.testing.assert_allclose(test @ matrix @ j, expected, rtol=1e-10)
        step = np.array([0, 0, 1e-7])
        dz = (direct(x, y, k, step)[0] - direct(x, y, k, -step)[0]) / (2 * step[2])
        slopes = mutual(boom, mast, k, shift, derivative=True)
        np.testing.assert_allclose(test @ slopes[2] @ j, dz, rtol=1e-8)

    def test_distant_electrically_thick_rings(self):
        # At 5,000 source radii the static kernel is almost constant around
        # each ring. The phase still varies by up to 2*k*a = 5.04 radians.
        k = 180.0
        shift = np.array([70.0, 0.0, 0.0])
        source = round.Path([0, 0, 0], [0, 0, 1]).line(0.028, 2).tube(0.014, m=1)
        target = round.Path([0, 0, 0], [0, 0, 1]).line(0.026, 2).tube(0.01, m=1)
        j = coefficients(source)
        test = coefficients(target)
        trial = ring_samples(source, k, j, angles=32)
        points = ring_samples(target, k, test, angles=32)
        electric, _ = direct(points, trial, k, shift)
        matrix = mutual(target, source, k, shift)
        np.testing.assert_allclose(test @ matrix @ j, electric, rtol=2e-10)

    def test_coherent_radiation_and_slopes(self):
        # For real basis currents the Hermitian cross terms are Re L
        # and i Im(-K). Recover both independently by integrating the
        # interference of two physical far fields over all directions.
        target, source = tetrahedron(), bend()
        k = 3.0
        shift = np.array([0.13, -0.21, 1.5])
        j = coefficients(source).real
        test = coefficients(target).real
        x, jt = samples(target, test)
        y, js = ring_samples(source, k, j)
        z, w = np.polynomial.legendre.leggauss(14)
        phi = (2 * np.pi / 28) * np.arange(28)
        z, phi = np.repeat(z, len(phi)), np.tile(phi, len(z))
        rho = np.sqrt(1 - z**2)
        n = np.stack([rho * np.cos(phi), rho * np.sin(phi), z], axis=1)
        weight = ETA * (k / (4 * np.pi)) ** 2 * (2 * np.pi / 28) * np.repeat(w, 28)
        # Translating the receiver multiplies its conjugate amplitude
        # by exp(-i k n dot shift).
        integrate = np.vstack((weight, -1j * k * n.T * weight))
        a = np.exp(1j * k * n @ (x + shift).T) @ jt
        b = np.exp(1j * k * n @ y.T) @ js
        b -= n * np.sum(n * b, axis=1, keepdims=True)
        electric = integrate @ np.sum(a.conj() * b, axis=1)
        magnetic = integrate @ np.sum(-np.cross(n, a).conj() * b, axis=1)
        value = mutual(target, source, k, shift, dielectric=True, order=8)
        slope = mutual(target, source, k, shift, dielectric=True, order=8, derivative=True)
        matrix = np.stack([value, *slope])
        np.testing.assert_allclose(test @ matrix[:, : target.n].real @ j, electric, rtol=1e-7)
        np.testing.assert_allclose(
            1j * (test @ matrix[:, target.n :].imag @ j), magnetic, rtol=1e-7
        )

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
