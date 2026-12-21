"""Topological and work controls on the finite-jacket reference model."""

import unittest

import numpy as np

from ...assembly.feed.geometry import Resolution
from .geometry import contours


class Topology(unittest.TestCase):
    def setUp(self):
        self.air, self.material = contours(Resolution(rim=0.01, axial=3.0))

    def test_no_line_charge_at_any_junction(self):
        for domain in (self.air, self.material):
            total = np.asarray(domain.D.sum(axis=0)).ravel() / 2
            np.testing.assert_allclose(total, 0, atol=1e-13)
        half = self.air.count // 2
        upper = np.asarray(self.air.D[: 2 * half].sum(axis=0)).ravel() / 2
        np.testing.assert_allclose(upper[:-3], 0, atol=1e-13)
        np.testing.assert_allclose(upper[-3:], -1, atol=1e-13)

    def test_shared_flux_and_closed_contact(self):
        a, d = self.air, self.material

        def panels(g):
            return np.flatnonzero(g.M[::2].getnnz(axis=1))

        ia = panels(a)
        ii = panels(d)
        self.assertEqual(len(ia), 2 * len(ii))
        for s, u in zip(ia[: len(ii)], ii, strict=True):
            np.testing.assert_equal(a.start[s], d.start[u])
            for attr, dim in (("J", 3), ("M", 2), ("D", 2)):
                x = getattr(a, attr)[dim * s : dim * (s + 1)]
                y = getattr(d, attr)[dim * u : dim * (u + 1)]
                self.assertEqual((x - y).nnz, 0)
        end = len(ii)
        np.testing.assert_equal(d.start[end:, 0], 1)
        np.testing.assert_equal(d.tangent[end:, 1], -1)
        self.assertEqual(d.M[2 * end :].nnz, 0)
        self.assertEqual(d.J[3 * end].indices.item(), d.J[3 * end - 2].indices.item())
        self.assertEqual(d.J[-2].indices.item(), d.J[0].indices.item())
