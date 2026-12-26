"""Real wave averages on triangles due to circular sheets and annuli."""

import unittest
from dataclasses import replace

import numpy as np

from antsolve.solvers.joint import mixed, round
from antsolve.solvers.joint._shell_face import caps, gram
from antsolve.solvers.joint.types import ETA
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.quadrature import gauss, panel
from tests.joint.test_mutual import bend


def annulus(source, end, radius):
    """Independent fixed Gauss rule across the annulus at either endpoint."""
    center, _, e, f = source.frame(-1 if end else 0, end)
    phi = (2 * np.pi / 32) * np.arange(32)
    radial = np.cos(phi[:, None]) * e + np.sin(phi[:, None]) * f
    u, w = gauss(96)
    t = u[:, None]
    r = source.a + (radius - source.a) * t
    points = center + r[:, None] * radial
    velocity = t[:, None] * radial
    c = np.array([0, 2, -3, 12, 64, -20])
    h = 1 + t * c - np.minimum(c, 0)
    shapes = np.column_stack((np.ones_like(t), (1 - 2 * t) / h**2 - 2 * c * t * (1 - t) / h**3))
    weights = source.a * w[:, None] * shapes / len(phi)
    return points.reshape(-1, 3), velocity.reshape(-1, 3), weights.repeat(len(phi), axis=0)


def direct(target, source, radius, offset, *, k=0.0, ends=False):
    """Cartesian product of independent triangle, axial or radial, and angular grids."""
    t, w = gauss(14)
    a, b = np.meshgrid(t, t)
    nodes = np.stack((1 - a, a * (1 - b), a * b), axis=-1).reshape(-1, 3)
    weights = (2 * a * np.outer(w, w)).ravel()
    samples = annulus if ends else panel
    grids = [samples(source, j, radius) for j in range(2 if ends else source.panels)]
    rows = []
    for x in nodes @ target.xyz:
        row = []
        for y, velocity, basis in grids:
            d = (x + offset)[:, None] - y
            r2 = np.einsum("ijk,ijk->ij", d, d)
            r = np.sqrt(r2)
            wave = weights[:, None] * np.exp(-1j * k * r) / (4 * np.pi * r)
            g = wave.real
            gradient = -np.einsum("ij,ijk->kj", ((1 + 1j * k * r) * wave).real / r2, d)
            slope = -np.einsum("ij,ji->j", gradient, velocity)
            row.append(np.vstack((g.sum(axis=0), gradient, slope)) @ basis)
        rows.append(np.hstack(row))
    return np.stack(rows, axis=1)


class ShellFace(unittest.TestCase):
    def test_bend_and_tilted_faces(self):
        # Unequal triangle areas test the use of area averages on the target.
        t = tetrahedron()
        target = replace(t, points=t.points * [0.053, 0.041, 0.077])
        tube = bend()
        offset = np.array([0.083, -0.075, 0.136])
        for m, radius in ((0, tube.a), (2, tube.a), (2, 0.023), (9, 0.023)):
            source = replace(tube, m=m)
            g = gram(target, source, radius, offset)
            slope = gram(target, source, radius, offset, derivative=True)
            self.assertEqual(g.shape, (4, 2 * (2 * m + 2)))
            self.assertEqual(slope.shape, (4, *g.shape))
            for out in (g, slope):
                self.assertEqual(out.dtype, np.float64)
                self.assertTrue(out.flags.c_contiguous)
            actual = np.stack((g, *slope))
            ref = direct(target, source, radius, offset)
            scale = np.max(abs(ref), axis=(1, 2))
            np.testing.assert_array_less(np.max(abs(actual - ref), axis=(1, 2)), 2e-9 * scale)

    def test_wave_and_both_annuli(self):
        # The second end follows a quarter turn. Test all seven profiles
        # on each end, including a thin jacket near the static limit.
        source = bend()
        t = tile()
        target = replace(t, points=t.points * [0.053, 0.041, 0])
        offset = np.array([0.097, -0.067, 0.24])
        for fn, radius, k in (
            (gram, 0.023, 2.0),
            (caps, 0.023, 2.0),
            (caps, source.a * 1.0001, 0.0),
        ):
            with self.subTest(annuli=fn is caps, radius=radius):
                g = fn(target, source, radius, offset, k=k)
                slope = fn(target, source, radius, offset, k=k, derivative=True)
                ref = direct(target, source, radius, offset, k=k, ends=fn is caps)
                scale = np.max(abs(ref), axis=(1, 2), keepdims=True)
                np.testing.assert_allclose(
                    np.stack((g, *slope)) / scale, ref / scale, rtol=2e-7, atol=1e-10
                )

    def test_cap_close_to_tile(self):
        # A tile faces the first annulus of a single straight panel.
        source = round.Path([0, 0, 0], [0, 0, 1]).line(0.011, 1).tube(0.003, m=0)
        t = tile()
        target = replace(t, points=t.points * 0.0005)
        x = np.array([0.0034, -0.0001, -0.001, 0.004])

        def evaluate(x, **kwargs):
            return caps(target, source, x[3], x[:3], k=12.0, **kwargs)

        slope = evaluate(x, derivative=True)
        h = 4e-8
        fd = np.stack([(evaluate(x + d) - evaluate(x - d)) / (2 * h) for d in h * np.eye(4)])
        np.testing.assert_allclose(slope, fd, rtol=2e-6, atol=2e-8)
        fine = evaluate(x, derivative=True, order=12)
        self.assertLess(np.max(abs(slope - fine)), 2e-9 * np.max(abs(fine)))

    def test_narrow_gap_and_fresh_differences(self):
        # A tilted tile almost tangent to a straight source. The closest
        # corner is about one fifth of the outer radius from the sheet.
        source = round.Path([0, 0, 0], [0, 0, 1], [1, 2, 0]).line(0.006, 1).tube(0.003, m=3)
        target = tile()
        p, q = target.points[:, :2].T
        points = np.column_stack((0.0002 * p, 0.0014 * p, 0.0011 * q))
        target = replace(target, points=points)
        x = np.array([0.0048, -0.0005, 0.0023, 0.004])

        def evaluate(x, **kwargs):
            return gram(target, source, x[3], x[:3], **kwargs)

        slope = evaluate(x, derivative=True)
        for derivative, actual in ((False, evaluate(x)), (True, slope)):
            fine = evaluate(x, order=12, derivative=derivative)
            self.assertLess(np.max(abs(actual - fine)), 2e-9 * np.max(abs(fine)))
        h = 5e-8
        fd = np.stack([(evaluate(x + d) - evaluate(x - d)) / (2 * h) for d in h * np.eye(4)])
        np.testing.assert_allclose(slope, fd, rtol=2e-7, atol=1e-7)

    def test_bare_mixed_static_limit(self):
        # i Z/ETA tends to sign^T G D for every charge-carrying column.
        # D includes 1/k on the mean. Normalize columns independently.
        source = bend()
        target = tile()
        offset = np.array([0.13, -0.21, 1.5])
        k = 1e-6
        _, d = round.maps(source, k)
        scale = abs(d).max(axis=0)
        keep = scale > 0
        for derivative in (False, True):
            g = gram(target, source, source.a, offset, derivative=derivative)
            if derivative:
                g = g[:3]
            expected = (g[..., 0, :] - g[..., 1, :]) @ d
            z = mixed.mutual(target, source, k, offset, order=8, derivative=derivative)
            actual = (1j / ETA) * z[..., 0, :]
            np.testing.assert_allclose(
                actual[..., keep] / scale[keep],
                expected[..., keep] / scale[keep],
                rtol=2e-8,
                atol=2e-14,
            )

    def test_large_common_origin(self):
        # Dyadic vertices and centroids make the centering exact in both
        # frames, isolating the effect of the separately supplied offset.
        t = tile()
        local = replace(t, points=t.points * (3 / 64))
        origin = 2.0**20 * np.array([1, -1, 0.75])
        moved = replace(local, points=local.points + origin)
        offset = np.array([0.1, -0.07, 0.03])

        def tube(start):
            return round.Path(start, [0, 0, 1]).line(1 / 32, 1).tube(1 / 256, m=1)

        for fn in (
            lambda x, y: mixed.mutual(x, y, 2.0, offset),
            lambda x, y: gram(x, y, 1 / 256, offset, k=2.0),
            lambda x, y: caps(x, y, 1 / 128, offset, k=2.0),
        ):
            np.testing.assert_allclose(
                fn(moved, tube(origin)), fn(local, tube(np.zeros(3))), rtol=1e-12, atol=1e-14
            )

    def test_invalid_and_unresolved(self):
        t, s = tile(), bend()
        offset = [0.1, 0.2, 0.3]
        for radius in (0.01, np.nan, 0.08):
            with self.assertRaises(ValueError):
                gram(t, s, radius, offset)
        with self.assertRaises(TypeError):
            gram(t, s, s.a, offset, derivative=1)
        for fn in (gram, caps):
            for k in (-1, True, np.nan, np.inf, [1]):
                with self.assertRaises(ValueError):
                    fn(t, s, 0.023, offset, k=k)
        with self.assertRaisesRegex(ValueError, "outer radius"):
            caps(t, s, s.a, offset)
        with self.assertRaises(ValueError):
            gram(t, s, s.a, offset, order=4)
        with self.assertRaises(ValueError):
            gram(t, s, s.a, offset[:2])
        with self.assertRaisesRegex(ValueError, "contact"):
            gram(t, s, s.a, [-0.5, -0.5, 0.05])
