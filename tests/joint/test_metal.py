"""Open metal tested independently of a dielectric, tube or plate coupling."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import mesh, metal
from antsolve.solvers.joint.types import Port
from tests.joint.fixtures import tile


class Metal(unittest.TestCase):
    def test_sheet_edges_and_grading(self):
        center = [-0.15, 0, 0]
        for graded in (False, True):
            with self.subTest(graded=graded):
                s = metal.sheet(center, 0.5, 4, graded=graded)
                self.assertEqual(s.triangles.shape, (32, 3))
                self.assertEqual(s.n, 40)
                self.assertEqual(np.count_nonzero(s.mapping == 0), 16)
                lengths = np.diff(np.unique(s.points[:, 1]))
                self.assertEqual(lengths[0] < lengths[1], graded)
                a, b, c = s.xyz.transpose(1, 0, 2)
                area = np.cross(b - a, c - a) / 2
                self.assertTrue((area[:, 0] > 0).all())
                np.testing.assert_allclose(area.sum(0), [0.25, 0, 0])
                np.testing.assert_allclose((s.points.max(0) + s.points.min(0)) / 2, center)
                # A normal field does no work on in-plane current.
                v = metal.drive(Port(s, np.tile([1, 0, 0], (32, 1))))
                np.testing.assert_array_equal(v, np.zeros(40))

    def test_diagonal_unit_flux(self):
        # Unit square split along x=y. One ampere crossing from x>y
        # to x<y has integrated vector current (-1,1,0)/6 in each half.
        for shift in ([0, 0, 0], [2**40, 2**39, 2**38]):
            s = tile()
            s = replace(s, points=s.points + shift)
            v = metal.drive(Port(s, [[0, 6, 2], [3, 0, -1]]))
            np.testing.assert_allclose(v, [0.5], rtol=1e-14)
            self.assertEqual(v.dtype, np.float64)

    def test_fixed_inputs(self):
        live = torch.tensor(1.0, requires_grad=True)
        for center, side, cells in (
            ([0, 0, np.nan], 1, 5),
            ([0, 1], 1, 5),
            ([0, 1, 2], 0, 3),
            ([1, 1, 1], 1j, 4),
            ([0, 0, 0], [1], 3),
            ([1, 1, 1], live, 4),
            ([live, 0, 0], 1, 2),
            ([0, 0, 0], 1, True),
            ([0, 0, 0], 1, 1.5),
            ([0, 0, 0], 1, 10**20),
        ):
            with self.subTest(center=center, side=side, cells=cells), self.assertRaises(ValueError):
                metal.sheet(center, side, cells)
        for field in ([[0, 0, 1]], np.ones((2, 3), complex), np.full((2, 3), np.inf), live):
            with self.assertRaises(ValueError):
                metal.drive(Port(tile(), field))
        forged = replace(tile(), mapping=np.full((2, 3), np.iinfo(np.int32).max, np.int32))
        with self.assertRaises(ValueError):
            metal.drive(Port(forged, np.ones((2, 3))))

    def test_off_axis_metal_and_reversal(self):
        # Scalene facets avoid ties for the shortest integration edge.
        points = np.array(
            [[0, 0, 0], [0.23, 0, 0], [0.2, 0.14, 0], [0, 0.12, 0.03], [0.08, 0.06, 0.007]]
        )
        faces = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
        field = np.array([[1, 0, 0], [0.5, 0, 0.3], [0, 0, 0], [-0.5, 1, 0]])
        rot = np.array([[2, -1, 2], [2, 2, -1], [-1, 2, 2]]) / 3

        def solve(p, t, e):
            s = mesh.surface(p, t)
            z = metal.matrix(s, 6.0)
            np.testing.assert_allclose(z, z.T, rtol=1e-13)
            self.assertEqual(z.dtype, np.complex128)
            v = metal.drive(Port(s, e))
            x = np.linalg.solve(z, v)
            self.assertGreater((v @ x).real, 0)
            return z, v, x

        z, v, x = solve(points, faces, field)
        p = points @ rot + [0.1, 0.7, -0.3]
        for sign in (-1, 1):
            zz, vv, xx = solve(p, faces[:, ::sign], field @ rot)
            np.testing.assert_allclose(vv, sign * v, rtol=2e-14, atol=2e-16)
            np.testing.assert_allclose(zz, z, rtol=2e-7)
            np.testing.assert_allclose(xx, sign * x, rtol=2e-7)
