"""External dielectric references for the Antsolve joint solver."""

import unittest

import numpy as np
import torch

from antsolve.solvers.joint import solid
from antsolve.solvers.joint.integrals import smooth_rule
from antsolve.solvers.joint.types import ETA
from .fixtures import tetrahedron, tile


def volume(body, center):
    a, b, c = (body.xyz - center).transpose(1, 0, 2)
    return np.sum(a * np.cross(b, c)) / 6


def plane_wave(body, k):
    """Edge tests of a unit x-polarized wave traveling along +z."""
    rule = smooth_rule()
    points = rule[:, :3] @ body.xyz
    incident = np.exp(-1j * k * points[:, :, 2]) * rule[:, 3]
    # Area cancels 1/(2*area). E points along x, ETA H along y.
    basis = (points[:, :, None, :2] - body.xyz[:, None, :, :2]) / 2
    local = np.einsum("fq,fqbc->fbc", incident, basis)
    tested = np.zeros((body.n, 2), complex)
    np.add.at(tested, np.abs(body.mapping) - 1, np.sign(body.mapping[:, :, None]) * local)
    return tested.T.ravel()


class SolidGeometry(unittest.TestCase):
    def test_cube_seams_are_shared_and_outward(self):
        center = np.array([-0.075, 0.025, 0.155])
        for n in (1, 2, 5):
            with self.subTest(divisions=n):
                q = solid.cube(center, 0.08, n)
                self.assertEqual(q.points.shape, (6 * n**2 + 2, 3))
                self.assertEqual(q.n, 18 * n**2)
                self.assertAlmostEqual(volume(q, center), 0.08**3)
                np.testing.assert_allclose(np.max(abs(q.points - center), axis=1), 0.04)
                np.testing.assert_array_equal(
                    np.sort(q.mapping.ravel()), np.r_[-q.n : 0, 1 : q.n + 1]
                )

    def test_inscribed_and_equal_volume_spheres(self):
        center = np.array([1.0, -0.2, 0.1])
        target = 4 * np.pi * 0.1**3 / 3
        for level in (1, 2, 3):
            with self.subTest(level=level):
                a = solid.sphere(center, 0.1, level)
                b = solid.sphere(center, 0.1, level, match_volume=True)
                self.assertEqual(a.points.shape, (10 * level**2 + 2, 3))
                self.assertEqual(a.n, 30 * level**2)
                np.testing.assert_array_equal(a.triangles, b.triangles)
                np.testing.assert_allclose(np.linalg.norm(a.points - center, axis=1), 0.1)
                self.assertLess(volume(a, center), target)
                self.assertAlmostEqual(volume(b, center), target)

    def test_fixed_geometry(self):
        p = np.zeros(3)
        for f in (solid.cube, solid.sphere):
            for args in (
                (p, 1, 0),
                (p, 1, 2.5),
                (p, 1, True),
                (p, 1, 10**9),
                (p, -1, 2),
                (p, [1], 2),
                ([0, 0], 1, 2),
                ([0, 0, np.inf], 1, 2),
                (p, torch.tensor(1.0, requires_grad=True), 2),
            ):
                with self.subTest(constructor=f, args=args), self.assertRaises(ValueError):
                    f(*args)


class Transmission(unittest.TestCase):
    def test_rejects_open_faces_active_or_ambiguous_material(self):
        with self.assertRaises(ValueError):
            solid.matrix(tile(), 10, 2)
        for eps in (
            0,
            -1,
            np.nan,
            np.inf,
            2 + 0.1j,
            True,
            [2],
            torch.tensor(2.0, requires_grad=True),
        ):
            with self.subTest(eps=eps), self.assertRaises(ValueError):
                solid.matrix(tetrahedron(), 10, eps)

    def test_material_derivative_including_air(self):
        body = tetrahedron()
        for eps in (1, 2 - 0.2j):
            with self.subTest(eps=eps):
                derivative = solid.matrix(body, 1, eps, derivative=True)
                step = 1e-4 if eps == 1 else 1e-4j
                centered = (
                    solid.matrix(body, 1, eps + step) - solid.matrix(body, 1, eps - step)
                ) / (2 * step)
                self.assertLess(
                    np.linalg.norm(derivative - centered) / np.linalg.norm(derivative), 2e-8
                )

    def test_mie_forward_and_back_amplitudes_and_slopes(self):
        # Mie amplitudes and material slopes at ka=1, in V for a 1 V/m wave.
        # See the mie and mie_slope columns of experiments/joint/solid/sphere.csv
        # at revision 273dcf1.
        k, eps = 10.0, 4 - 0.2j
        body = solid.sphere([0, 0, 0], 0.1, 2, match_volume=True)
        rhs = plane_wave(body, k)
        # Match the operator used by surface assembly.
        matrix = solid.matrix(body, k, eps, loop_correction=True)
        derivative = solid.matrix(body, k, eps, loop_correction=True, derivative=True)
        q = np.linalg.solve(matrix, rhs)
        dq = np.linalg.solve(matrix, -derivative @ q)
        # The backward radiation has the opposite sign for magnetic currents.
        reverse = rhs.copy()
        reverse[body.n :] *= -1
        analyzer = -1j * k * ETA / (4 * np.pi) * np.stack((rhs.conj(), reverse))
        np.testing.assert_allclose(
            analyzer @ q, [0.06619463 - 0.02326814j, 0.03104429 - 0.01763200j], rtol=0.005
        )
        np.testing.assert_allclose(
            analyzer @ dq, [0.016615894 - 0.008922418j, 0.001681679 - 0.005448750j], rtol=0.01
        )


if __name__ == "__main__":
    unittest.main()
