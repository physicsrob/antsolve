"""Small checks independent of the archived twelve-rod replay."""

from dataclasses import replace
import unittest

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import metal
from antsolve.solvers.joint.bond import bonded_rod
from antsolve.solvers.joint.types import K_PER_HZ

from .model import RADIUS, SIDE, geometry, grid
from .observe import solve
from .sector import diagonal, eighth, matrix


class Square(unittest.TestCase):
    def test_fixed_metal_and_drive(self):
        for height, mhz in ((0.074, 886.73), (0.803, 91.22)):
            cfg = grid(height, mhz, 0)
            for disk in (False, True):
                port, span = geometry(height, cfg, disk=disk)
                s = port.surface
                a, b, c = s.xyz.transpose(1, 0, 2)
                # Exclude the small polygonal hole at the open tube's base.
                hole = cfg.around * RADIUS**2 * np.sin(2 * np.pi / cfg.around) / 2
                self.assertAlmostEqual(np.cross(b - a, c - a)[:, 2].sum() / 2, SIDE**2 - hole)
                on = port.drive[:, 2] != 0
                np.testing.assert_allclose(port.drive[on, 2] * span, 1)
                np.testing.assert_allclose(np.linalg.norm(s.xyz[on, :, :2], axis=-1), RADIUS)
                self.assertAlmostEqual(s.xyz[on, :, 2].max(), span)
                self.assertAlmostEqual(s.points[:, 2].max(), height)
                self.assertEqual(len(eighth(port).surface.xyz) * 8, len(s.xyz))

    def test_asymmetry(self):
        port = bonded_rod(SIDE, SIDE, 0.295, RADIUS, 0.005)
        drive = port.drive.copy()
        drive[0, 2] += 1
        with self.assertRaisesRegex(ValueError, "asymmetric"):
            eighth(replace(port, drive=drive))

    def test_unrestricted(self):
        # Intentionally coarse, to afford every edge and every direction.
        # Compare the same discretization, never its resistance to measurement.
        hz = 117.76e6
        port = bonded_rod(SIDE, SIDE, 0.601, RADIUS, 0.005, axial=5, rings=3, divisions=4, cap=True)
        reference = DefaultSolver().solve_surfaces(port, frequency_hz=hz, order=8)
        row = solve([eighth(port)], hz * K_PER_HZ, order=8)
        np.testing.assert_allclose(row["impedance"][0], 2 * reference.impedance.item(), rtol=1e-7)
        half = diagonal(port)
        b = metal.drive(half)
        current = 2 * b @ np.linalg.solve(matrix(half.surface, hz * K_PER_HZ, 8, diagonal=True), b)
        np.testing.assert_allclose(current, reference.current.item(), rtol=1e-7)
        self.assertLess(row["residual"], 1e-7)
        self.assertLess(row["reciprocity"], 1e-4)
        self.assertLess(row["balance"], 1e-3)
        self.assertTrue(0 < row["below"][0] < 1)


if __name__ == "__main__":
    unittest.main()
