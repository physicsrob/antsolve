"""Compare surface interactions with independent direct field integration."""

import unittest
from dataclasses import replace

import numpy as np

from antsolve.solvers.joint.coupling import mutual
from tests.joint.fixtures import tetrahedron, tile
from tests.joint.quadrature import direct, samples


class Interactions(unittest.TestCase):
    def test_independent_fields_in_both_directions(self):
        source = tile()
        target = tetrahedron()
        j = np.array([2 + 1j])
        test = np.array([1 + 1j, 0.25, 0.1j, -0.2, 2j, 0.3])
        shift = np.array([0.13, -0.21, 1.65])
        k = 2.0
        matrix = mutual(target, source, k, shift, dielectric=True)
        a, b = samples(target, test), samples(source, j)
        e, h = direct(a, b, k, shift)
        ee, hh = direct(b, a, k, -shift)
        n = target.n
        np.testing.assert_allclose(test @ matrix[:n] @ j, e, rtol=5e-7)
        np.testing.assert_allclose(test @ matrix[n:] @ j, h, rtol=5e-7)
        # Reverse excitation from electric and scaled magnetic currents.
        # Duality changes the sign of the K block in the reverse reaction.
        np.testing.assert_allclose(j @ matrix[:n].T @ test, ee, rtol=5e-7)
        np.testing.assert_allclose(j @ (-matrix[n:].T) @ test, -hh, rtol=5e-7)

    def test_analytic_translation_for_all_three_axes(self):
        target, source = tetrahedron(), tile()
        shift = np.array([0.1, 0.2, 1.5])
        k = 2.0

        def block(delta):
            return mutual(target, source, k, delta, dielectric=True)

        d = mutual(target, source, k, shift, dielectric=True, derivative=True)
        self.assertEqual(d.shape, (3, 12, 1))
        for step in [1e-4, 5e-5]:
            approx = np.stack(
                [(block(shift + h) - block(shift - h)) / (2 * step) for h in step * np.eye(3)]
            )
            np.testing.assert_allclose(d, approx, rtol=2e-7, atol=1e-8)
        reverse = mutual(source, target, k, -shift, derivative=True)
        np.testing.assert_allclose(d[:, :6], -reverse.transpose(0, 2, 1), rtol=2e-12, atol=2e-12)

    def test_close_metal_reactions_refine(self):
        a, b = tile(), tile()
        shift = np.array([0.12, 0.21, 0.23])
        for derivative in (False, True):
            val = mutual(a, b, 1.35, shift, derivative=derivative)
            high = mutual(a, b, 1.35, shift, derivative=derivative, order=8)
            self.assertLess(np.linalg.norm(val - high) / np.linalg.norm(high), 1e-5)
            reverse = mutual(b, a, 1.35, -shift, derivative=derivative)
            np.testing.assert_allclose(val, -reverse if derivative else reverse, rtol=1e-11)

    def test_malformed_inputs_and_unresolved_gap(self):
        a = tile()
        for args in [
            dict(k=0, offset=[0, 0, 1]),
            dict(k=2, offset=[1, 1]),
            dict(k=2, offset=[0, np.nan, 1]),
            dict(k=2, offset=[0, 0, 1], order=1),
        ]:
            with self.assertRaises(ValueError):
                mutual(a, a, **args)
        labels = a.mapping.copy()
        labels[0, 0] = np.iinfo(np.int32).min
        with self.assertRaises(ValueError):
            mutual(a, replace(a, mapping=labels), 1, [0, 0, 1])
        with self.assertRaisesRegex(ValueError, "contact"):
            mutual(a, a, 1, [0, 0, 0])
