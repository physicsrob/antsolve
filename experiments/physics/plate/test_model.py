"""Off-surface fields checked against currents integrated as elementary dipoles."""

from math import pi
import unittest

import numpy as np

from ...bends import rwg
from .model import assemble, electric, fields, magnetic


def _direct(m, current, obs, order=24):
    """No charge moments or edge cancellations in this source integral."""
    tri = m.mesh.points[m.mesh.triangles]
    out = (m.inc @ current).reshape(-1, 3)
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2)
    # Collapse toward a different vertex from the field projector.
    bary = np.stack(((1 - u) * v, u, (1 - u) * (1 - v)), axis=2).reshape(-1, 3)
    weight = np.outer(w, w).ravel() * (1 - u.ravel()) / 2
    p = bary @ tri
    j = 0.5 * (p * out.sum(1)[:, None, None] - np.einsum("tf,tfc->tc", out, tri)[:, None])
    j = (j * weight[None, :, None]).reshape(-1, 3)
    d = obs - p.reshape(-1, 3)
    r = np.linalg.norm(d, axis=-1)
    ray = d / r[:, None]
    g = np.exp(-1j * m.k * r) / (4 * pi * r)
    s = (1 + 1j * m.k * r) / r**2
    e = (g * (m.k**2 - s)) @ j
    e += (g * (3 * s - m.k**2) * np.einsum("ij,ij->i", ray, j)) @ ray
    h = (-g * s) @ np.cross(d, j)
    return -1j * rwg.ETA / m.k * e, h


class PlateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m = assemble(level=1, around=4, plate=8)
        cls.i = cls.m.solve()

    def test_metal_partition(self):
        m = self.m
        self.assertEqual(m.nwire, 308)
        self.assertEqual(len(m.v) - m.nwire, 176)
        np.testing.assert_array_equal(m.bare().Z, assemble(around=4, plate=0).Z)
        self.assertLess(np.linalg.norm(m.Z @ self.i - m.v), 1.0e-11)
        tr = m.mesh.points[m.mesh.triangles[m.tube_faces :]]
        self.assertTrue((tr[..., 0] == -0.15).all())
        areas = np.cross(tr[:, 1] - tr[:, 0], tr[:, 2] - tr[:, 0]) / 2
        self.assertTrue((areas[:, 0] > 0).all())
        np.testing.assert_allclose(areas.sum(0), [0.25, 0, 0])

    def test_independent_dyadic(self):
        pts = np.array([[-0.113, 0.021, 0.123], [-0.036, 0.01, 0.177], [0.23, 0.41, -0.19]])
        m = self.m
        e, h = fields(m, pts, order=16)
        np.testing.assert_array_equal(e, electric(m, pts, order=16))
        np.testing.assert_array_equal(h, magnetic(m, pts, order=16))
        edge = np.random.default_rng(1982).normal(size=(len(m.v), 2)) @ np.array([1, 1j])
        for i in [self.i, edge]:
            a, b = np.moveaxis([_direct(m, i, p) for p in pts], 1, 0)
            for got, ref in ((e, a), (h, b)):
                diff = np.linalg.norm((got @ i).reshape(-1, 3) - ref, axis=-1)
                self.assertLess(np.max(diff / np.linalg.norm(ref, axis=-1)), 2.0e-7)


if __name__ == "__main__":
    unittest.main()
