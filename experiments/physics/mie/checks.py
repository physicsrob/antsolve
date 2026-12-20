"""Independent controls for the reference targets. Run with unittest."""

import unittest
from math import pi

import numpy as np
from numpy.testing import assert_allclose
from scipy.special import roots_legendre, spherical_jn, spherical_yn

from . import fields, sphere, wire


def direct_self(k, a, d, epsilon, eta=376.73, order=32):
    """Unscaled interface solution at moderate order."""
    y = k * d
    z = np.zeros(2, complex)
    for n in range(1, order + 1):
        (tm, te), _ = fields._interface(n, k * a, np.sqrt(epsilon))
        h = spherical_jn(n, y) - 1j * spherical_yn(n, y)
        t = h / y + spherical_jn(n, y, True) - 1j * spherical_yn(n, y, True)
        z[0] += (2 * n + 1) * n * (n + 1) * tm * (h / y)**2
        z[1] += (2 * n + 1) * (tm * t**2 + te * h**2) / 2
    return eta * k**2 / (4 * pi) * z


def free_slope(k, a, points, directions, eta=376.73):
    """Volume integral of two free-space fields, without spherical waves."""
    weights, unit, _, _ = fields.angles(32)
    node, w = roots_legendre(16)
    result = np.zeros((len(points), len(points)), complex)
    for radius, dr in zip(a * (1 + node) / 2, a * w / 2):
        delta = radius * unit[:, None, :] - points
        r = np.linalg.norm(delta, axis=2, keepdims=True)
        u = delta / r
        q = 1 / (k * r)
        e = (1 - 1j * q - q**2) * directions
        e += (-1 + 3j * q + 3 * q**2) * u * (u * directions).sum(axis=2, keepdims=True)
        e *= -1j * eta * k * np.exp(-1j * k * r) / (4 * pi * r)
        result += dr * radius**2 * np.einsum("n,nid,njd->ij", weights, e, e)
    return -1j * k / eta * result


def point_budget(epsilon, orientation, order=24):
    k, eta, a = 10., 376.73, .1
    p = np.array([0., 0., .2])
    direction = np.eye(3)[(2, 0)[orientation]]
    moments = [np.array(pair)[:, 0] for pair in sphere._features(k, a, [p], [direction], order, eta)]

    def far(unit):
        return -1j * eta * k / (4 * pi) * np.exp(1j * k * (unit @ p))[:, None] * direction

    return fields.observe(k, a, epsilon, eta, moments, far)


def tube_budget(epsilon, current, features, center=wire.CENTER):
    moments = [np.array([current @ tm, current @ te]) for tm, te in features]
    return fields.observe(wire.K, wire.RADIUS, epsilon, wire.ETA, moments,
                          lambda unit: wire.farfield(unit, current, center))


class Reference(unittest.TestCase):
    def test_direct_and_slopes(self):
        k, a, d = 10., .1, .2
        for eps in (2., 4 - .2j):
            z, dd, de = sphere.self_slopes(k, a, d, eps)
            assert_allclose(z, direct_self(k, a, d, eps), rtol=3e-13)
            h = 1e-6
            dz = direct_self(k, a, d + h, eps) - direct_self(k, a, d - h, eps)
            assert_allclose(dd, dz / (2 * h), rtol=2e-9)
            dz = direct_self(k, a, d, eps + h) - direct_self(k, a, d, eps - h)
            assert_allclose(de, dz / (2 * h), rtol=1e-8)

    def test_scaled_at_extremes(self):
        # At ka=.01 the naive squared outgoing functions overflow near n=60.
        # The direct calculation can still supply a safe lower-order control.
        for k, order in ((.1, 32), (200., 60)):
            expected = direct_self(k, .1, .2, 4., order=order)
            actual = sphere.self_loading(k, .1, .2, 4., order=64)
            assert_allclose(actual, expected, rtol=5e-12)

    def test_nonaxial_matrix(self):
        p = np.array([[0., 0., .2], [0., 0., -.25], [.16, .06, -.1], [.15, -.2, .1]])
        d = np.array([[0., 0., 1], [0., 1., 0.], [.6, -.8, 0.], [.4, .5, .3]])
        unity = sphere.reaction(10., .1, p, d, 1.)
        assert_allclose(unity, 0., atol=1e-12)
        slope = sphere.reaction(10., .1, p, d, 1., material_derivative=True)
        assert_allclose(slope, free_slope(10., .1, p, d), rtol=2e-11, atol=3e-12)
        z = sphere.reaction(10., .1, p, d, 4 - .2j)
        assert_allclose(z, z.T, atol=1e-12, rtol=1e-13)
        assert_allclose(z, sphere.reaction(10., .1, p[:, [1, 2, 0]], d[:, [1, 2, 0]], 4 - .2j),
                        atol=1e-12)
        for i, (point, direction) in enumerate(zip(p, d)):
            r = np.linalg.norm(point)
            radial = (point @ direction / r)**2
            tangential = direction @ direction - radial
            expected = sphere.self_loading(10., .1, r, 4 - .2j) @ [radial, tangential]
            assert_allclose(z[i, i], expected, rtol=3e-13)

    def test_point_fields(self):
        for eps in (2., 4 - .2j):
            z, dd, de = sphere.self_slopes(10., .1, .2, eps)
            for i in range(2):
                b = point_budget(eps, i)
                total = (376.73 * 100 / (6 * pi) + z[i].real) / 2
                self.assertGreaterEqual(b.absorption, 0)
                assert_allclose(b.absorption, b.inward, atol=2e-11)
                assert_allclose(total, b.radiation + b.absorption, rtol=2e-13)
                assert_allclose(de[i], b.material, rtol=2e-12)
                assert_allclose(dd[i], -b.translation[2], rtol=3e-11)

    def test_close_gap(self):
        # The leading electrostatic image at a planar interface is radial
        # for a normal source and reverses for a tangential source.
        k, a, gap, eps = 10., .1, .0005, 4 - .2j
        z = sphere.self_loading(k, a, a + gap, eps, order=4096)
        image = 1j * 376.73 * (eps - 1) / (eps + 1) / (16 * pi * k * gap**3)
        assert_allclose(z, [image, image / 2], rtol=.012)
        with self.assertRaises(ValueError):
            sphere.self_loading(k, a, a, eps)

    def test_wire_feedback(self):
        modes, eps = 32, 4 - .2j
        w = wire.bare(modes, 4096)
        features = wire.project(modes, 128, 4, 16)
        feed = wire.solve(w, features, eps)
        assert_allclose(feed.shift, .5788354979 + 1.8921498679j, atol=2e-9, rtol=0)
        b = tube_budget(eps, feed.current, features)
        assert_allclose(b.absorption, b.inward, atol=1e-12)
        assert_allclose((feed.bare + feed.shift).real / 2, b.radiation + b.absorption, rtol=2e-12)
        assert_allclose(feed.derivative, b.material, rtol=1e-12)
        h = 1e-5
        shifts = []
        for sign in (-1, 1):
            center = wire.CENTER + [h * sign, 0., 0.]
            p = wire.project(modes, 128, 4, 16, center)
            shifts.append(wire.solve(w, p, eps).shift)
        assert_allclose((shifts[1] - shifts[0]) / (2 * h), b.translation[0], rtol=1e-7)
