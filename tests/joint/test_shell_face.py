"""Direct Coulomb averages on triangles due to circular charge sheets."""

from dataclasses import replace
import unittest

import numpy as np

from necneo.solvers.joint import mixed, round
from necneo.solvers.joint._shell_face import gram
from necneo.solvers.joint.types import ETA
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.test_mutual import bend
from tests.joint.test_shell import gauss, panel


def direct(target, source, radius, offset):
    """Cartesian product of independent triangle, axial and angular grids."""
    t, w = gauss(14)
    a, b = np.meshgrid(t, t)
    nodes = np.stack((1 - a, a * (1 - b), a * b), axis=-1).reshape(-1, 3)
    weights = (2 * a * np.outer(w, w)).ravel()
    rows = []
    for x in nodes @ target.xyz:
        row = []
        for j in range(source.panels):
            y, normal, basis = panel(source, j, radius)
            d = (x + offset)[:, None] - y
            r2 = np.einsum("ijk,ijk->ij", d, d)
            g = weights[:, None] / (4 * np.pi * np.sqrt(r2))
            gradient = -np.einsum("ij,ijk->kj", g / r2, d)
            slope = -np.einsum("ij,ji->j", gradient, normal)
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

    def test_invalid_and_unresolved(self):
        t, s = tile(), bend()
        offset = [0.1, 0.2, 0.3]
        for radius in (0.01, np.nan, 0.08):
            with self.assertRaises(ValueError):
                gram(t, s, radius, offset)
        with self.assertRaises(TypeError):
            gram(t, s, s.a, offset, derivative=1)
        with self.assertRaises(ValueError):
            gram(t, s, s.a, offset, order=4)
        with self.assertRaises(ValueError):
            gram(t, s, s.a, offset[:2])
        with self.assertRaisesRegex(ValueError, "contact"):
            gram(t, s, s.a, [-0.5, -0.5, 0.05])
