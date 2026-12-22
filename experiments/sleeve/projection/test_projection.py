"""Analytic controls for the volume integral and the recovered radial profiles."""

from math import pi
from unittest import TestCase

import numpy as np

from antsolve.solvers.joint import TubePath, _polarization
from antsolve.solvers.joint.types import ETA

from ..extension import recover
from .sources import samples
from .study import volume


class ProjectionStudy(TestCase):
    def test_point_dipole(self):
        # Unit z-directed P at the origin, observed on the equator and axis.
        k, r = 3.4, 0.23
        probe = r * np.eye(3)[[0, 2]]
        point = [(np.zeros((1, 3)), np.array([[0.0, 0.0, 1.0]]), 0.0)]
        (e, h), _, _ = volume(k, point, probe, False)
        g = np.exp(-1j * k * r) / (4 * pi * r)
        c = (1 + 1j * k * r) / r**2
        np.testing.assert_allclose(
            e[:, 2], -1j * ETA * g * np.array([k * k - c, 2 * c]), rtol=1e-14
        )
        np.testing.assert_allclose(h[0, 1], k * r * g * c, rtol=1e-14)
        np.testing.assert_array_equal(e[:, :2], 0)
        np.testing.assert_array_equal(h[1], 0)

    def test_constant_axial_polarization(self):
        # A unit through-flux has only axial field, uniform within the
        # annulus. Its volume integral and both end charges are known.
        k, a, b, length = 3.4, 0.001, 0.0015, 0.03
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(length, 3).tube(a, m=1)
        _, count = _polarization.sizes(tube, ends=True)
        p = np.zeros(count)
        p[18:24:3] = p[-14::7] = 1
        local = recover(tube, b, p)
        probe = np.array([[0.0, 0.0, 2 * length]])
        quad = samples(tube, b, local, probe, 12)
        (e, h), norm, moment = volume(k, quad, probe, False)
        np.testing.assert_allclose(moment, [0, 0, k * a * length], rtol=1e-12, atol=1e-18)
        np.testing.assert_allclose(norm, a * a * length / (pi * (b * b - a * a)), rtol=1e-12)
        np.testing.assert_allclose(h, 0, atol=1e-15)
        # For an axial probe contract the dyadic, integrate radius
        # analytically, then integrate over source height.
        x, w = np.polynomial.legendre.leggauss(24)
        z = (3 - x) * length / 2

        def boundary(radius):
            r = np.hypot(z, radius)
            return radius**2 * np.exp(-1j * k * r) * (1 + 1j * k * r) / r**3

        expected = (-1j * ETA * a * length / (4 * pi * (b * b - a * a))) * (
            w @ (boundary(b) - boundary(a))
        )
        np.testing.assert_allclose(e[0, 2], expected, rtol=2e-12)

    def test_uniform_circulation(self):
        # Uniform azimuthal P on a circular loop has no electric dipole.
        # Its magnetic moment is the flux times the mean area of a turn.
        a, b, radius = 0.001, 0.0015, 0.003
        x, y, z = np.eye(3)
        path = TubePath(radius * x, y, first=x)
        for tangent in (-x, -y, x, y):
            path.arc(radius, tangent, 1)
        tube = path.tube(a, m=1, closed=True)
        _, count = _polarization.sizes(tube, ends=True)
        p = np.zeros(count)
        p[24:36:3] = 1
        local = recover(tube, b, p)
        dipole, moment = np.zeros(3), np.zeros(3)
        for xyz, flux, _ in samples(tube, b, local, [], 9):
            dipole += flux.sum(axis=0)
            moment += np.cross(xyz, flux).sum(axis=0) / 2
        mean_area = pi * (radius**2 + (a * a + b * b) / 4)
        np.testing.assert_allclose(dipole, 0, atol=1e-18)
        np.testing.assert_allclose(moment, a * mean_area * z, rtol=1e-12, atol=1e-20)
