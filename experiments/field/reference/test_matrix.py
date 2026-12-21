"""A synthetic two-body solve to check projection, reaction and translation signs."""

import unittest

import numpy as np

from . import matrix, projection


class SmallSystem(unittest.TestCase):
    def test_solved_impedance_slopes(self):
        rng = np.random.default_rng(78)
        w_xyz = np.array(
            [[2.5, 0.025, 15], [0.0, 0.025, 1.0], [0.0, -0.025, 1.0], [0.0, 0.025, 7.0]]
        )
        r_xyz = np.array([[0.0, 0.076, 2.0], [0.0, 0.096, 9.0], [0.0, 0.086, 14.0]])
        left = rng.normal(size=(w_xyz.size, 3))
        right = rng.normal(size=(r_xyz.size, 2))

        def solve(lift, gap):
            wire = projection.Map([projection.Block(w_xyz, np.arange(3), left)], 3)
            rod = projection.Map([projection.Block(r_xyz + [0, gap, 0], np.arange(2), right)], 2)
            space = matrix.Geometry(wire, rod, lift)
            ground = matrix.Ground(space)
            d = ground.project(space)
            a = np.block([[d.wire, d.cross.T], [d.cross, d.rod]])
            a += np.eye(5) * (500 + 40j)
            v = np.array([1.0, 0.5, 0.1, 0.0, 0.0])
            j = np.linalg.solve(a, v)
            z = 1 / (v @ j)
            u = wire.points(j[:3])
            c = rod.points(j[3:])
            height = z**2 * ground.height.bilinear(u, c)
            horizontal = 2 * z**2 * (c.ravel() @ (ground.gap @ u.ravel()))
            return z, height, horizontal

        _, height, horizontal = solve(0.0, 0.0)
        h = 1e-4
        dh = (solve(h, 0.0)[0] - solve(-h, 0.0)[0]) / (2 * h)
        dg = (solve(0.0, h)[0] - solve(0.0, -h)[0]) / (2 * h)
        self.assertLess(abs(height / dh - 1), 1e-6)
        self.assertLess(abs(horizontal / dg - 1), 1e-6)
