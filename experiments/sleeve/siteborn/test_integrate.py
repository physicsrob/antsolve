"""Test both complex products on mixed fields, without a surface solve."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from antsolve.solvers.joint.types import ETA

from .integrate import moments
from .solve import model, save_air, signature


class TestMoments(TestCase):
    def test_sum_before_or_after(self):
        # Different phases include destructive interference in the loss.
        x = np.array([[3j, 2 + 3j, -5], [1 + 5j, 6, 7j]])
        components = {"metal": x, "wall": -x / 2, "soil": x[:, ::-1].conj() / 3}
        w = np.array([0.25, 0.5])
        z, k = 2 + 3j, 0.15
        terms = list(moments(components, w, z, k))
        self.assertEqual(len(terms), 6)
        self.assertLess(next(p for a, b, _, p in terms if (a, b) == ("metal", "wall")), 0)
        e = sum(components.values())
        dz = -1j * z**2 * k / ETA * sum(v * row.dot(row) for v, row in zip(w, e, strict=True))
        dp = k / (2 * ETA) * sum(v * np.vdot(row, row).real for v, row in zip(w, e, strict=True))
        self.assertAlmostEqual(sum(t[2] for t in terms), dz, places=14)
        self.assertAlmostEqual(sum(t[3] for t in terms), dp, places=14)

    def test_frozen_current(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "sample.npz"
            source = dict(metal=np.array([2j, 1 - 1j]))
            save_air(path, "same", 5j, source)
            save_air(path, "same", 5j, source)
            with self.assertRaisesRegex(ValueError, "different air model"):
                save_air(path, "different", 5j, source)
            with self.assertRaisesRegex(ValueError, "changed metal"):
                save_air(path, "same", 5j, dict(metal=-source["metal"]))
            save_air(path, "same", 5j, source)

    def test_wall_control_baseline(self):
        guide, wall = model("guide"), model("wall6")
        self.assertEqual(signature(guide.without_solid()), signature(wall.without_solid()))
        self.assertNotEqual(signature(guide), signature(wall))
