"""Annulus against circular walls, including their common rim."""

from math import pi
import unittest

import numpy as np

from necneo.solvers.joint import _cap_side, round
from tests.joint.test_shell import X, Y, Z, gauss, panel


def profiles(t):
    c = np.array([0.0, 2.0, -3.0, 12.0, 64.0, -20.0])
    a = 1 - np.minimum(c, 0)
    slopes = (a - (2 * a + c) * t[:, None]) / (a + c * t[:, None]) ** 3
    return np.column_stack((np.ones_like(t), slopes))


def coaxial(a, b, length, outer):
    """Integrate the side arclength first for k=0, then the chord angle."""
    u, w = gauss(128)
    t = np.r_[u**4 / 2, 1 - u**4 / 2]
    weights = a * np.tile(2 * w * u**3, 2)[:, None] * profiles(t) / (4 * pi)
    phi = pi * u**4
    angular = 2 * np.sin(phi / 2) ** 2
    r = a + (b - a) * t[:, None]
    s = b if outer else a
    dr = (b - a) * (t[:, None] - outer)
    h = np.sqrt(dr**2 + 2 * r * s * angular)
    d = np.hypot(h, length)
    slope = (dr * (t[:, None] - outer) + (s * t[:, None] + r * outer) * angular) / h
    # F = integral of 1/R over 0 <= z <= L. J = integral of (z/L)/R.
    f = np.arcsinh(length / h)
    j = length / (d + h)
    df = -length * slope / (h * d)
    dj = -j * slope / d
    values = np.stack(
        [weights.T @ field @ (4 * u**3 * w) for field in (f, f - 2 * j, df, df - 2 * dj)]
    )
    return values.reshape(2, 2, 7).transpose(0, 2, 1)


class CapSide(unittest.TestCase):
    def test_analytic_axial_integral(self):
        a = 0.000315
        for b, length in ((0.00185, 0.2032), (0.00185, 2e-6), (a * 1.0001, 0.008)):
            tube = round.Path(20 * Z, X).line(length, 1).tube(a, m=1)
            for outer in (False, True):
                reference = coaxial(a, b, length, outer)
                for slope, expected in zip((False, True), reference, strict=True):
                    with self.subTest(b=b, length=length, outer=outer, derivative=slope):
                        actual = _cap_side.gram(
                            tube, tube, b, b if outer else a, 0 * Z, local=True, derivative=slope
                        )
                        self.assertEqual(actual.shape, (14, 4))
                        self.assertEqual(actual.dtype, np.float64)
                        np.testing.assert_array_equal(actual[:, 1:-1], 0)
                        np.testing.assert_allclose(
                            actual[:7], actual[7:] * [1, 1, 1, -1], atol=0, rtol=1e-13
                        )
                        error = np.max(abs(actual[:7, ::3] - expected)) / np.max(abs(expected))
                        self.assertLess(error, 2e-8)

    def test_curved_rim_and_return(self):
        a, b = 0.000315, 0.00185
        path = round.Path(0.2 * Z, X, Y + 2 * Z)
        tube = path.arc(0.004, Y, 1).arc(0.005, -X, 1).line(0.014, 1).tube(a, m=2)
        for outer in (False, True):

            def gram(radius, derivative=False, order=8):
                return _cap_side.gram(
                    tube,
                    tube,
                    radius,
                    radius if outer else a,
                    0 * Z,
                    order=order,
                    derivative=derivative,
                    local=True,
                    k=12.5,
                )

            step = 1e-8
            slope = gram(b, True)
            fd = (gram(b + step) - gram(b - step)) / (2 * step)
            self.assertLess(np.max(abs(slope - fd)), 2e-8 * np.max(abs(slope)))
            for derivative in (False, True):
                refined = gram(b, derivative, order=13)
                err = abs(gram(b, derivative) - refined)
                self.assertLess(np.max(err), 2e-9 * np.max(abs(refined)))

    def test_cartesian_disjoint(self):
        x = round.Path(0 * X, X, Z).arc(0.01, Y, 1).tube(0.001)
        y = round.Path(0 * X, Z, X - Y).line(0.008, 1).arc(0.01, X, 1).tube(0.001, m=2)
        b, s = 0.0015, 0.0018
        for end, shift in ((0, 0.024 * X - 0.018 * Y), (1, 0.15 * Z)):
            args = (x, y, b, s, shift)
            k = 12.5
            value = _cap_side.gram(*args, k=k)
            slopes = _cap_side.gram(*args, k=k, derivative=True)
            self.assertEqual(value.shape, (14, 12))
            self.assertEqual(slopes.shape, (5, 14, 12))
            actual = np.stack([value, *slopes])[:, end * 7 : (end + 1) * 7, 6:]
            reference = cartesian(*args, k, end, 1)
            scale = np.max(abs(reference), axis=(1, 2))
            error = np.max(abs(actual - reference), axis=(1, 2)) / scale
            self.assertLess(error.max(), 2e-9)


def cartesian(x, y, b, s, shift, k, end, panel_index):
    """Independent tensor grid using both azimuths and both physical normals."""
    center, _, e, f = x.frame(end * (x.panels - 1), end)
    points, normals, basis = panel(y, panel_index, s)
    phi = np.arange(24)[:, None] * (2 * pi / 24)
    normal = np.cos(phi) * e + np.sin(phi) * f
    t, w = gauss(88)
    weights = (x.a / len(phi)) * w[:, None] * profiles(t)
    out = np.zeros((6, 7, basis.shape[1]))
    for u, row in zip(t, weights, strict=True):
        r = x.a + (b - x.a) * u
        d = (center + shift + r * normal)[:, None] - points
        dist = np.linalg.norm(d, axis=2)
        value = np.cos(k * dist) / (4 * pi * dist)
        slope = -(value + k * np.sin(k * dist) / (4 * pi)) / dist**2
        gradient = d * slope[..., None]
        fields = np.stack(
            [
                value,
                *gradient.transpose(2, 0, 1),
                u * np.einsum("ijk,ik->ij", gradient, normal),
                -np.einsum("ijk,jk->ij", gradient, normals),
            ]
        )
        out += row[None, :, None] * (fields.sum(axis=1) @ basis)[:, None]
    return out
