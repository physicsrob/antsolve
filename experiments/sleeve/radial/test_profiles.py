"""Independent checks on the material elimination."""

import unittest

import numpy as np
from scipy import sparse

from antsolve.solvers.joint import TubePath

from .profiles import condensed, exact, forms, section


class Profiles(unittest.TestCase):
    def setUp(self):
        self.tube = TubePath((0, 0, 0), (0, 0, 1)).line(2, 7, grading=2).tube(1, m=0)

    def test_original(self):
        """One uniform axial profile against exact radial integrals."""
        for d in (1.5, 1.85 / 0.315):
            R, A = section(d, 0, False, order=24)
            span, log = d * d - 1, np.log(d)
            first = 0.5 - log / span
            second = ((d**4 - 1) / 4 - span + log) / span**2
            np.testing.assert_allclose(2 * np.pi * R, [[log, -first], [-first, second]], rtol=5e-13)
            np.testing.assert_allclose(2 * np.pi * A, [[2 / span]], rtol=5e-13)

    def test_quadrature(self):
        for d in (1.5, 1.85 / 0.315):
            for n, rational in ((5, True), (6, True), (8, False)):
                coarse = section(d, n, rational, order=24)
                fine = section(d, n, rational, order=80)
                for a, b in zip(coarse, fine, strict=True):
                    scale = np.sqrt(np.diag(b)[:, None] * np.diag(b))
                    self.assertLess(np.max(abs(a - b) / scale), 1e-11)

    def test_elimination(self):
        """Compare the banded reduction against one full dense block solve."""
        tube, b = self.tube, 1.85 / 0.315
        mass, derivative, H = forms(tube)
        for rational in (False, True):
            R, A = section(b, 6, rational, order=128)
            flux = sparse.block_diag([sparse.eye(H.shape[0])] + [derivative] * 7)
            full = (
                flux.T @ sparse.kron(R, H) @ flux + sparse.block_diag([H * 0, sparse.kron(A, mass)])
            ).toarray()
            n = 2 * tube.panels
            keep = np.r_[0:n, n + 1 : 2 * n - 1 : 2, n : 2 * n - 1 : 2]
            eliminate = np.arange(len(keep), len(full))
            coupling = full[np.ix_(eliminate, keep)]
            response = np.linalg.solve(full[np.ix_(eliminate, eliminate)], coupling)
            metric = condensed(tube, b, 6, rational=rational)
            np.testing.assert_allclose(
                metric, full[np.ix_(keep, keep)] - coupling.T @ response, atol=1e-11, rtol=1e-10
            )

    def test_limit(self):
        """Each nested space decreases the form to the Bessel limit."""
        for b in (1.5, 1.85 / 0.315):
            limit = exact(self.tube, b)
            self.assertGreater(np.linalg.eigvalsh(limit).min(), 0)
            for rational in (True, False):
                before = condensed(self.tube, b, 0)
                for n in (1, 2, 4, 5, 6):
                    after = condensed(self.tube, b, n, rational=rational)
                    for matrix in (before - after, after - limit):
                        self.assertGreater(np.linalg.eigvalsh(matrix).min(), -1e-11)
                    before = after
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(32, 8).tube(1, m=0)
        np.testing.assert_allclose(condensed(tube, 1.5, 8), exact(tube, 1.5), atol=1e-11)
