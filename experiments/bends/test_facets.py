"""The sheet must meet edge to edge and remain open only at the intended tips."""

from math import pi, sqrt
from pathlib import Path
import unittest

import numpy as np

from . import facets

X, Y, Z = np.eye(3)
FAN = Path(__file__).resolve().parents[2] / "benchmarks/models/fan_60.nec"
FAN_LINES = np.array(
    [
        [float(u) for u in line.split()[3:9]]
        for line in FAN.read_text().splitlines()
        if line.startswith("GW")
    ]
).reshape(-1, 2, 3)


def _radial(p, shape):
    """Vector from the nearest point on the analytic sweep axis to each sample."""
    if shape is facets.straight:
        return p - p[:, 2:] * Z
    if shape is facets.bend:
        r = 0.010
        v = p - r * (X - Z)
        phi = np.arctan2(np.maximum(0, v[:, 2:]), np.maximum(0, -v[:, :1]))
        center = r * ((1 - np.cos(phi)) * X + (np.sin(phi) - 1) * Z)
        center = np.where(p[:, 2:] <= -r, p[:, 2:] * Z, center)
        center = np.where(p[:, :1] >= r, p[:, :1] * X, center)
        return p - center
    d = []
    for start, end in FAN_LINES:
        axis = end - start
        u = np.clip((p - start) @ axis / (axis @ axis), 0, 1)
        d.append((p - start) - u[:, None] * axis)
    nearest = np.linalg.norm(d, axis=-1).argmin(axis=0)
    return np.asarray(d)[nearest, np.arange(len(p))]


def _edges(mesh):
    triangles = mesh.triangles
    return np.vstack([triangles[:, [i, (i + 1) % 3]] for i in range(3)])


class FacetTests(unittest.TestCase):
    def test_surfaces(self):
        for fn, total, radius, tips in (
            (facets.straight, 26, 0.001, [-0.25 * Z, 0.25 * Z]),
            (facets.bend, 28, 0.001, [-0.25 * Z, 0.25 * X]),
            (facets.fan, 42, 0.0005, FAN_LINES[1:, 1]),
        ):
            for q, n, flip in ((1, 4, False), (2, 8, True), (3, 12, False), (4, 16, True)):
                with self.subTest(shape=fn.__name__, q=q, n=n):
                    mesh = fn(q, n, flip=flip, checker=q >= 3)
                    self.assertEqual(mesh.hz, 299792458)
                    self.assertEqual(len(mesh.triangles), 2 * total * n * q)
                    points = mesh.points
                    np.testing.assert_allclose(
                        np.linalg.norm(_radial(points, fn), axis=1), radius, rtol=0, atol=2e-16
                    )
                    # Winding points away from the axis on each face.
                    p = points[mesh.triangles]
                    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
                    self.assertTrue(np.all((normal * _radial(p.mean(axis=1), fn)).sum(axis=1) > 0))
                    e = _edges(mesh)
                    self.assertEqual(len(e), len(np.unique(e, axis=0)))
                    edge, count = np.unique(np.sort(e, axis=1), axis=0, return_counts=True)
                    self.assertEqual(count.max(), 2)
                    self.assertEqual(len(points) - len(edge) + len(p), 2 - len(tips))
                    rim = edge[count == 1]
                    self.assertEqual(len(rim), n * len(tips))
                    for tip in tips:
                        mask = np.linalg.norm(points[rim] - tip, axis=-1)
                        self.assertEqual(np.all(abs(mask - radius) < 1.0e-14, axis=1).sum(), n)

    def test_checker_changes_half_the_diagonals_only(self):
        for fn in (facets.straight, facets.bend, facets.fan):
            base = fn()
            flip = fn(flip=True)
            other = fn(checker=True)
            np.testing.assert_array_equal(base.points, other.points)
            np.testing.assert_array_equal(base.drive, other.drive)
            same = (base.triangles == other.triangles).all(axis=1)
            np.testing.assert_array_equal(same[::2], same[1::2])
            np.testing.assert_array_equal(other.triangles[~same], flip.triangles[~same])
            # A warped quadrilateral would change the physical surface when split.
            p = base.points[base.triangles]
            normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
            normal /= np.linalg.norm(normal, axis=1, keepdims=True)
            np.testing.assert_allclose(normal[::2], normal[1::2], rtol=0, atol=1.0e-13)
            grid = same[::2].reshape(-1, 8)
            self.assertTrue((grid[:-1] != grid[1:]).all())
            self.assertTrue((grid != np.roll(grid, 1, axis=1)).all())

    def test_fan_welds_three_matching_half_rims_per_node(self):
        n = 12
        mesh = facets.fan(2, n)
        edges = set(map(tuple, _edges(mesh)))
        angle = np.linspace(0, pi, n // 2 + 1)
        h = 0.0005 * np.sin(angle)
        y = 0.0005 * np.cos(angle)
        for side in (-1, 1):
            for slope, z in ((sqrt(3), 1), (-1 / sqrt(3), 1), (0, -1)):
                # Horizontal/branch, branch/bridge and horizontal/bridge.
                seam = np.column_stack((side * (0.01 + h * slope), y, h * z))
                distance = np.linalg.norm(mesh.points[None] - seam[:, None], axis=2)
                self.assertLess(distance.min(axis=1).max(), 1.0e-14)
                ids = distance.argmin(axis=1)
                for a, b in zip(ids[:-1], ids[1:], strict=True):
                    self.assertIn((a, b), edges)
                    self.assertIn((b, a), edges)

    def test_one_volt_on_the_same_uniform_drive(self):
        for fn, axis, low, high, a in (
            (facets.straight, Z, -0.25 / 21, 0.25 / 21, 0.001),
            (facets.bend, Z, -0.050, -0.025, 0.001),
            (facets.fan, X, -0.005, 0.005, 0.0005),
        ):
            for flip in (False, True):
                n = 12
                mesh = fn(2, n, flip=flip)
                on = mesh.drive.any(axis=1)
                p = mesh.points[mesh.triangles[on]]
                self.assertAlmostEqual((p @ axis).min(), low)
                self.assertAlmostEqual((p @ axis).max(), high)
                np.testing.assert_allclose(
                    mesh.drive[on] * (high - low), np.tile(axis, (len(p), 1)), atol=1.0e-15
                )
                area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
                self.assertAlmostEqual(
                    area.sum(), (high - low) * 2 * n * a * np.sin(pi / n), places=15
                )
