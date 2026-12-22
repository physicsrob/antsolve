"""Mutual interactions of two disjoint dielectric bodies in air."""

from dataclasses import replace
import unittest

import numpy as np

from antsolve.solvers.joint.coupling import mutual
from antsolve.solvers.joint.solid import cube
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.test_coupling import direct, samples


class SeparatedSolids(unittest.TestCase):
    def test_four_reactions_against_direct_fields_in_both_directions(self):
        a, b = tetrahedron(), tetrahedron()
        b = replace(b, points=b.points * np.array([0.7, 0.5, 0.6]))
        u = np.array([1 + 1j, 0.25, 0.1j, -0.2, 2j, 0.3])
        v = np.array([0.4j, -1.2, 0.8, 0.3, 0.1, 0.5 + 1j])
        offset = np.array([0.19, -0.21, 1.65])
        for target, source, test, current, shift in [(a, b, u, v, offset), (b, a, v, u, -offset)]:
            # Integrate the dyadic field of J. For M/eta, electromagnetic
            # duality turns (E, eta H) into (-eta H, E) in the exterior.
            e, h = direct(samples(target, test), samples(source, current), 2.0, shift)
            z = mutual(target, source, 2.0, shift, dielectric=True, source_dielectric=True)
            blocks = z.reshape(2, target.n, 2, source.n)
            projected = np.einsum("i,aibj,j->ab", test, blocks, current)
            np.testing.assert_allclose(projected, [[e, -h], [h, e]], rtol=5e-7)

    def test_rectangular_blocks_and_translation_reciprocity(self):
        a, b = cube([0, 0, 0], 0.45, 1), tetrahedron()
        shift = np.array([0.42, -0.31, 1.8])

        def block(target, source, offset, derivative=False):
            return mutual(
                target,
                source,
                1.7,
                offset,
                dielectric=True,
                source_dielectric=True,
                derivative=derivative,
            )

        # Reversal changes the sign only of mixed J and M blocks. Slopes get
        # another minus sign because offset always means target minus source.
        for derivative in (False, True):
            z = block(a, b, shift, derivative)
            reverse = block(b, a, -shift, derivative)
            expected = z.swapaxes(-2, -1).copy()
            expected[..., : b.n, a.n :] *= -1
            expected[..., b.n :, : a.n] *= -1
            if derivative:
                expected *= -1
            np.testing.assert_allclose(reverse, expected, rtol=2e-11, atol=5e-12)

        dz = block(a, b, shift, True)
        self.assertEqual(dz.shape, (3, 2 * a.n, 2 * b.n))
        step = 5e-5
        for axis, h in enumerate(step * np.eye(3)):
            fd = (block(a, b, shift + h) - block(a, b, shift - h)) / (2 * step)
            np.testing.assert_allclose(dz[axis], fd, rtol=2e-7, atol=1e-8)

    def test_open_metal_target_and_solid_source(self):
        a, b = tile(), tetrahedron()
        shift = np.array([0.19, -0.21, 1.65])
        for derivative in (False, True):
            z = mutual(a, b, 2, shift, source_dielectric=True, derivative=derivative)
            reverse = mutual(b, a, 2, -shift, dielectric=True, derivative=derivative)
            expected = reverse.swapaxes(-2, -1).copy()
            expected[..., b.n :] *= -1
            np.testing.assert_allclose(z, -expected if derivative else expected, atol=1e-11)
        with self.assertRaisesRegex(ValueError, "edge label"):
            mutual(b, a, 2, shift, source_dielectric=True)
        with self.assertRaisesRegex(TypeError, "source_dielectric"):
            mutual(a, b, 2, shift, source_dielectric=1)
