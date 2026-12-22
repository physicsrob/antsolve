"""Check the shared roof rim independently of the tested voltage."""

import unittest
from math import sqrt

import numpy as np
import torch

from necneo.solvers.joint.bond import bonded_rod


ROD = dict(width=0.1, depth=0.1, length=0.060, radius=0.0008, span=0.0075)
CORNER = (0.0515 / sqrt(2),) * 2


class Geometry(unittest.TestCase):
    def test_roof_and_weld(self):
        for dimensions, offset, height in (
            ({}, (0, 0), 0),
            ({}, CORNER, 0.1),
            (dict(width=0.2), (-0.04, 0.015), 0.03),
        ):
            options = ROD | dimensions
            port = bonded_rod(**options, height=height, offset=offset, around=16)
            s = port.surface
            a, b, c = s.xyz.transpose(1, 0, 2)
            n = np.cross(b - a, c - a)
            roof = np.all(s.xyz[:, :, 2] == height, axis=1)
            self.assertTrue((n[roof, 2] > 0).all())
            hole = 8 * ROD["radius"] ** 2 * np.sin(np.pi / 8)
            self.assertAlmostEqual(n[roof, 2].sum() / 2, options["width"] * options["depth"] - hole)
            rod = s.xyz[:, :, 2].max(axis=1) > height
            wall = ~(roof | rod)
            for mask, center in ((rod, offset), (wall, (0, 0))):
                self.assertTrue(((n[mask, :2] * (a[mask, :2] - center)).sum(1) > 0).all())
            roof_edges = set(abs(s.mapping[roof].ravel())) - {0}
            rim = set(abs(s.mapping[rod].ravel())) & roof_edges
            self.assertEqual(len(rim), 16)
            self.assertEqual((s.mapping == 0).sum(), 16 + 4 * 4)
            self.assertTrue((port.drive[~rod] == 0).all())

    def test_symmetry_and_drive(self):
        axis = (0, 0.001, 0.002, 0.0075, 0.02, 0.04, 0.06)
        for height in (0, 0.1):
            port = bonded_rod(**ROD, height=height, axial=axis)

            def triangles(xyz):
                return {tuple(sorted(map(tuple, t))) for t in xyz}

            xyz = port.surface.xyz
            self.assertEqual(triangles(xyz), triangles(xyz[:, :, [1, 0, 2]]))
            self.assertEqual(triangles(xyz), triangles(xyz * [1, -1, 1]))
            raised = port.with_drive(0.02, 0.02)
            self.assertIs(raised.surface, port.surface)
            for p, start, span in ((port, 0.0, ROD["span"]), (raised, 0.02, 0.02)):
                active = p.drive[:, 2] != 0
                self.assertFalse((p.drive[:, :2] != 0).any())
                np.testing.assert_allclose(p.drive[active, 2], 1 / span)
                z = xyz[active, :, 2] - height
                np.testing.assert_allclose([z.min(), z.max()], [start, start + span], atol=1e-15)
            with self.assertRaisesRegex(ValueError, "cut"):
                port.with_drive(0.003, 0.005)

    def test_cap(self):
        port = bonded_rod(**ROD, cap=True, start=ROD["length"] - ROD["span"])
        s = port.surface
        self.assertEqual((s.mapping == 0).sum(), 16)
        cap = (s.xyz[:, :, 2] == ROD["length"]).all(axis=1)
        self.assertEqual(cap.sum(), 8)
        self.assertTrue((port.drive[cap] == 0).all())
        self.assertTrue((port.drive[~cap, 2] > 0).any())

    def test_inputs(self):
        for bad in (
            dict(offset=(0,)),
            dict(offset=(0.05, 0)),
            dict(offset=(False, 0)),
            dict(radius=0.04),
            dict(height=-0.1),
            dict(depth=[0.1]),
            dict(width=np.nan),
            dict(length=0),
            dict(radius=0),
            dict(cap=1),
            dict(axial=True),
            dict(axial=0),
            dict(axial=(0, 0.01, 0.005, 0.060)),
            dict(around=12),
            dict(divisions=1),
            dict(vertical=False),
            dict(rings=2.0),
            dict(start=-1),
            dict(span=0),
            dict(start=0.059),
            dict(span=1e-28),
            dict(axial=10**13),
            dict(divisions=2**70),
            dict(rings=np.uint64(2**60)),
            dict(offset=(torch.tensor(0.0, requires_grad=True), 0)),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                bonded_rod(**(ROD | bad))
