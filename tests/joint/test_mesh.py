"""A signed edge must join exactly two panels of the same oriented surface."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import mesh
from .fixtures import tetrahedron, tile


class Construction(unittest.TestCase):
    def test_edge_flux_and_numbering(self):
        for raw, closed in ((tile(), False), (tetrahedron(), True)):
            s = mesh.surface(raw.points.tolist(), raw.triangles, closed=closed)
            mesh.validate(raw, closed=closed)
            np.testing.assert_array_equal(s.points, raw.points)
            np.testing.assert_array_equal(s.triangles, raw.triangles)
            np.testing.assert_array_equal(s.mapping, raw.mapping)
            self.assertEqual(s.n, raw.n)
            # Opposite edge fluxes cancel, including after reindexing vertices.
            indices = np.arange(len(raw.points))[::-1]
            changed = mesh.surface(raw.points[indices], indices[raw.triangles], closed=closed)
            labels = changed.mapping.ravel()
            interior = labels[labels != 0]
            np.testing.assert_array_equal(np.sort(interior), np.r_[-s.n : 0, 1 : s.n + 1])
        f = tile()
        reversed_sheet = mesh.surface(f.points, f.triangles[:, ::-1])
        np.testing.assert_array_equal(reversed_sheet.mapping, -f.mapping[:, ::-1])

    def test_snapshot(self):
        raw = tile()
        s = mesh.surface(raw.points, raw.triangles)
        raw.points[:] = 0
        raw.triangles[:] = 0
        np.testing.assert_array_equal(s.points, tile().points)
        np.testing.assert_array_equal(s.triangles, tile().triangles)
        for a in (s.points, s.triangles, s.mapping):
            with self.assertRaises(ValueError):
                a.setflags(write=True)

    def test_solve_snapshot_of_view(self):
        t = tile()
        views = replace(
            t, points=t.points.view(), triangles=t.triangles.view(), mapping=t.mapping.view()
        )
        for a in (views.points, views.triangles, views.mapping):
            a.setflags(write=False)
        saved = mesh.snapshot(views)
        t.points[:] = np.nan
        t.triangles[:] = -1
        t.mapping[:] = 0
        mesh.validate(saved)
        with self.assertRaises(ValueError):
            mesh.snapshot(views)
        with self.assertRaises(ValueError):
            mesh.snapshot(replace(tile(), mapping=-tile().mapping))

    def test_booleans_cannot_become_indices_or_coordinates(self):
        t = tile()
        with self.assertRaises(ValueError):
            mesh.surface(t.points, [[False, 1, 2], [0, 2, 3]])
        with self.assertRaises(ValueError):
            mesh.coordinates([0.0, 1.0, True])
        with self.assertRaises(ValueError):
            mesh.coordinates([0.0, 1.0, torch.tensor(False)])
        with self.assertRaises(ValueError):
            mesh.surface(t.points, t.triangles, closed="false")

    def test_static_arrays_and_size(self):
        self.assertEqual(mesh.coordinates(0.5).shape, ())
        mesh.check_size(np.int64(20))
        for n in (-1, 0, True, 1e8, 1_000_001):
            with self.assertRaises(ValueError):
                mesh.check_size(n)
        for invalid in (1j, np.nan, (1, np.inf), True, [torch.tensor(1.0, requires_grad=True)]):
            with self.assertRaises(ValueError):
                mesh.coordinates(invalid)
        with torch.autograd.forward_ad.dual_level():
            live = torch.autograd.forward_ad.make_dual(torch.ones(3), torch.ones(3))
            with self.assertRaisesRegex(ValueError, "fixed"):
                mesh.coordinates(live)

    def test_reject_oversized_views_before_copy(self):
        s = tile()
        with self.assertRaisesRegex(ValueError, "too many coordinates"):
            mesh.surface(np.broadcast_to(0.0, (1_000_003, 3)), s.triangles)
        with self.assertRaisesRegex(ValueError, "1,000,000"):
            mesh.surface(s.points, np.broadcast_to(np.int64(0), (1_000_001, 3)))

    def test_open_and_closed(self):
        s = tile()
        t = tetrahedron()
        with self.assertRaises(ValueError):
            mesh.surface(s.points, s.triangles, closed=True)
        with self.assertRaisesRegex(ValueError, "closed metal"):
            mesh.surface(t.points, t.triangles)
        with self.assertRaisesRegex(ValueError, "outward"):
            mesh.surface(t.points, t.triangles[:, ::-1], closed=True)
        bad = s.triangles.copy()
        bad[1] = bad[1, ::-1]
        with self.assertRaisesRegex(ValueError, "orientation"):
            mesh.surface(s.points, bad)

    def test_invalid_panels(self):
        s = tile()
        for tri in (
            [],
            [[0, 1, 2]],
            [[0, 1, 3], [0, 3, 0]],
            [[0, 1, 2], [2, 1, 0]],
            [[0, 1, 3], [4, 3, 2]],
            [[0, 1, -1], [1, 2, 3]],
            s.triangles.astype(float),
        ):
            with self.subTest(tri=tri), self.assertRaises(ValueError):
                mesh.surface(s.points, tri)
        for bad in ([0, 0, 0], [1, 0, 0], [3, 0, 0], [np.nan, 1, 0]):
            points = s.points.copy()
            points[2] = bad
            with self.assertRaises(ValueError):
                mesh.surface(points, s.triangles)

    def test_bad_edges_and_pinched_vertex(self):
        a = tile()
        with self.assertRaisesRegex(ValueError, "nonmanifold edge"):
            mesh.surface(np.vstack((a.points, [2, 0, 1])), np.vstack((a.triangles, [0, 2, 4])))
        b = tetrahedron()
        second = np.where(b.triangles == 0, 0, b.triangles + 3)
        with self.assertRaisesRegex(ValueError, "nonmanifold vertex"):
            mesh.surface(
                np.vstack((b.points, -b.points[1:])),
                np.vstack((b.triangles, second[:, ::-1])),
                closed=True,
            )
        with self.assertRaisesRegex(ValueError, "connected"):
            mesh.surface(
                np.vstack((b.points, b.points + 2)),
                np.vstack((b.triangles, b.triangles + 4)),
                closed=True,
            )

    def test_folded_mesh(self):
        # Matching edge directions alone allow one triangle to fold
        # completely over its neighbour.
        s = tile()
        s.points[3] = [0.75, 0.25, 0.0]
        with self.assertRaisesRegex(ValueError, "folded edge"):
            mesh.surface(s.points, s.triangles)
        # Each adjacent pair is valid, but the fan has turned > 360 degrees.
        angle = np.deg2rad([0, 130, 260, 390])
        ring = np.stack((np.cos(angle), np.sin(angle), np.zeros_like(angle)), axis=1)
        with self.assertRaisesRegex(ValueError, "shared vertex"):
            mesh.surface(np.vstack((np.zeros(3), ring)), [[0, 1, 2], [0, 2, 3], [0, 3, 4]])

    def test_open_strip_crosses_itself(self):
        path = [(0, 0), (1, 1), (0, 1), (1, 0)]
        vertices = [[x, y, z] for x, y in path for z in [0, 1]]
        triangles = []
        for i in range(0, 6, 2):
            triangles.extend(((i, i + 2, i + 3), (i, i + 3, i + 1)))
        with self.assertRaisesRegex(ValueError, "self-intersection"):
            mesh.surface(vertices, triangles)

    def test_native_validation(self):
        s = tile()
        for bad in (
            replace(s, points=s.points.T),
            replace(s, points=s.points.astype("f4")),
            replace(s, triangles=s.triangles[:, ::-1]),
            replace(s, mapping=s.mapping.astype("i8")),
            replace(s, mapping=-s.mapping),
            replace(s, mapping=s.mapping.ravel()),
            replace(s, mapping=np.full_like(s.mapping, -(2**31))),
        ):
            with self.assertRaises(ValueError):
                mesh.validate(bad)


class Separation(unittest.TestCase):
    def test_coplanar_and_crossing(self):
        s = tile()
        across = mesh.surface(
            np.array([[-1, 0.45, -0.5], [2, 0.45, -0.5], [2, 0.55, 0.5], [-1, 0.55, 0.5]]),
            s.triangles,
        )
        for panel, position in (
            (s, [0.5, 0, 0]),
            (s, [1, 1, 0]),
            (s, [0, 1, 0]),
            (s, [0, 0, 0]),
            (across, [0, 0, 0]),
        ):
            with self.assertRaisesRegex(ValueError, "touch or intersect"):
                mesh.check_separation(s, panel, position)
        # Same bounds in x and y, disjoint after projection onto an in-plane edge.
        a = mesh.surface([[0, 0, 0], [1, 0, 0], [0.6, 0.6, 0], [0, 1, 0]], s.triangles)
        mesh.check_separation(a, a, [0.7, 0.7, 0])
        mesh.check_separation(s, s, [0, 0, 1e-11])
        mesh.check_separation(s, across, [0, 0, 0.50001])

    def test_inside_and_outside(self):
        t = tetrahedron()
        small = mesh.surface(0.05 * tile().points, tile().triangles)
        with self.assertRaisesRegex(ValueError, "inside"):
            mesh.check_separation(small, t, [-0.1, -0.1, -0.1], closed=True)
        with self.assertRaisesRegex(ValueError, "touch or intersect"):
            mesh.check_separation(small, t, [-0.3, -0.3, -0.31], closed=True)
        # Inside the bounding box but outside the tetrahedron.
        mesh.check_separation(small, t, [-0.6, -0.6, -0.6], closed=True)
        # An enclosing integration shell can surround the solid.
        shell = mesh.surface(t.points * 8, t.triangles, closed=True)
        mesh.check_separation(shell, t, [0.5, 0.5, 0.5], closed=True)
        with self.assertRaisesRegex(ValueError, "inside"):
            mesh.check_separation(t, shell, [-0.5, -0.5, -0.5], closed=True)

    def test_clearance_under_rigid_motion_and_scaling(self):
        q, _ = np.linalg.qr(np.array([[1.0, 2.0, -3.0], [2.0, -1.0, 0.0], [5.0, 1.0, 3.0]]))
        raw = tile()
        for scale in (1e-6, 1.0, 1e5):
            s = mesh.surface((raw.points @ q + 3) * scale, raw.triangles)
            with self.assertRaisesRegex(ValueError, "touch or intersect"):
                mesh.check_separation(s, s, np.array([1.0, 1.0, 0]) @ q * scale)
            mesh.check_separation(s, s, np.array([1.0, 1.0, 1e-9]) @ q * scale)

    def test_long_panel_cannot_drop_out_of_the_sweep(self):
        # One long interval starts before many shorter intervals but
        # remains a candidate to the end of the scan.
        tri = tile().xyz[:1]
        short = tri * 0.01 + np.arange(20)[:, None, None] * np.array([0.02, 0.0, 0.0])
        other = np.concatenate((tri, short))
        rows = list(mesh._pairs(tri + 0.5, other + 0.5 * np.array([0.0, 1.0, 1.0]), 0.0))
        self.assertEqual([(int(i), int(j)) for a, b in rows for i, j in zip(a, b)], [(0, 0)])

    def test_bad_shift(self):
        for bad in ([0], [0, 0, 0, 0], [0, 0, np.nan], torch.zeros(3, requires_grad=True)):
            with self.assertRaises(ValueError):
                mesh.check_separation(tile(), tile(), bad)


if __name__ == "__main__":
    unittest.main()
