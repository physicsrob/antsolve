"""An axis-aligned solid has one shared oriented boundary across all six faces."""

from unittest import TestCase
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint.solid import box, cube


class RectangularBoundary(TestCase):
    def test_wall_surface_and_volume(self):
        center = np.array([0, 0.301, 2.5])
        size = np.array([1.2, 0.15, 2.4])
        nx, ny, nz = counts = (4, 1, 8)
        body = box(center, size, counts)
        faces = 4 * (nx * ny + ny * nz + nz * nx)
        self.assertEqual(len(body.points), faces // 2 + 2)
        self.assertEqual(len(body.triangles), faces)
        self.assertEqual(body.n, 3 * faces // 2)
        # Every signed edge is shared, including the seams and the corners.
        np.testing.assert_array_equal(
            np.sort(body.mapping.ravel()), np.r_[-body.n : 0, 1 : body.n + 1]
        )
        lo, hi = center - size / 2, center + size / 2
        np.testing.assert_allclose(body.points.min(axis=0), lo)
        np.testing.assert_allclose(body.points.max(axis=0), hi)
        a, b, c = (body.xyz - center).transpose(1, 0, 2)
        area = np.cross(b - a, c - a) / 2
        self.assertTrue((np.einsum("ij,ij->i", area, a) > 0).all())
        np.testing.assert_allclose(abs(area).sum(axis=0), 2 * np.prod(size) / size)
        self.assertAlmostEqual((area * a).sum() / 3, np.prod(size))

    def test_diagonals_alternate_with_local_lattice_parity(self):
        for counts in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
            body = box((0, 0, 0), counts, counts)
            points = np.rint(body.points + np.asarray(counts) / 2).astype(int)
            for pair in body.triangles.reshape(-1, 2, 3):
                # An even cell uses the lower-left to upper-right diagonal.
                # The same diagonal appears on opposing faces.
                common = points[np.intersect1d(*pair)]
                self.assertEqual(len(common), 2)
                delta = common[1] - common[0]
                varied = delta != 0
                self.assertEqual(varied.sum(), 2)
                parity = common.min(axis=0)[varied].sum() % 2
                self.assertEqual(delta[varied].prod(), (-1) ** int(parity))

    def test_cube_order_is_preserved(self):
        center = (-0.075, 0.025, 0.155)
        for n in (1, 2, 3):
            a = cube(center, 0.08, n)
            b = box(center, (0.08,) * 3, (n,) * 3)
            for name in ("points", "triangles", "mapping"):
                np.testing.assert_array_equal(getattr(a, name), getattr(b, name))
        np.testing.assert_array_equal(
            cube(center, 0.08, 1).triangles,
            [
                (0, 1, 3),
                (0, 3, 2),
                (4, 6, 7),
                (4, 7, 5),
                (0, 4, 5),
                (0, 5, 1),
                (2, 3, 7),
                (2, 7, 6),
                (0, 2, 6),
                (0, 6, 4),
                (1, 5, 7),
                (1, 7, 3),
            ],
        )

    def test_rejects_invalid_counts_before_allocation(self):
        with patch("antsolve.solvers.joint.solid.np.indices", side_effect=AssertionError):
            for counts in (
                1,
                None,
                (2, 3),
                (1, 1, 1, 1),
                (1, 0, 1),
                (1, 2, -3),
                (True, 1, 2),
                (1.0, 2, 3),
            ):
                with self.subTest(counts=counts), self.assertRaises(ValueError):
                    box((0, 0, 0), (1, 2, 3), counts)
            for counts in (
                (2**80, 1, 1),
                (np.uint64(2**62), np.int32(1), np.int32(1)),
                (1, 1, 125000),
            ):
                with self.assertRaisesRegex(ValueError, "1,000,000"):
                    box((0, 0, 0), (1, 2, 3), counts)

    def test_static_and_resolvable(self):
        center = np.zeros(3)
        size = np.array([1.0, 2.0, 3.0])
        counts = (np.uint64(1), 2, 1)
        body = box(center, size, counts)
        size[:] = center[:] = 0
        np.testing.assert_array_equal(body.points.max(axis=0), [0.5, 1.0, 1.5])
        for arr in (body.points, body.triangles, body.mapping):
            with self.assertRaises(ValueError):
                arr.setflags(write=True)
        for size in (
            1,
            (1, 1),
            (1, 2, -3),
            (1, 2, 0),
            (1, 2, np.nan),
            (1, True, 3),
            (1 + 1j, 2, 3),
            (1, 2, torch.tensor(1.0, requires_grad=True)),
        ):
            with self.assertRaises(ValueError):
                box(center, size, counts)
        for center in ((0, 1), (np.inf, 0, 0), (1e20, 0, 0)):
            with self.assertRaises(ValueError):
                box(center, (1, 2, 3), counts)
