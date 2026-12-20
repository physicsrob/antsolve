"""Focused geometry, symmetry, unrestricted power and multiport checks."""

from dataclasses import replace
import unittest

import numpy as np

from .local import cases, local
from .model import matrix, mesh, radiation, solve
from .study import SMALL, measure


def _cuts(m, currents):
    """Compute mean current by horizontal cuts through the driven walls."""
    points, weights = np.polynomial.legendre.leggauss(2)
    flux = (m.inc @ currents).reshape(-1, 3)
    out = np.zeros(m.drive.shape[1], complex)
    for v, f, e in zip(m.vertices, flux, m.drive):
        if not e.any():
            continue
        # Each tube face has a horizontal edge and one opposite vertex.
        z = v[:, 2]
        (i,) = np.flatnonzero(np.roll(z, 1) == np.roll(z, -1))
        u, w = np.delete(v, i, axis=0)
        h = u[2] - z[i]
        area2 = np.linalg.norm(np.cross(u - v[i], w - v[i]))
        for t, weight in zip((1 + points) / 2, weights / 2):
            width = t * np.linalg.norm(w - u)
            jz = (z[i] + t * h - z) @ f / area2
            out += abs(h) * weight * e * width * jz
    return out * len(m.copies)


class Bond(unittest.TestCase):
    def test_rim_and_drives(self):
        m = mesh(replace(SMALL, sides=16, dipole=True))
        self.assertEqual(len(m.rim) * len(m.copies), 16)
        self.assertEqual(len(mesh(replace(SMALL, lift_mm=10)).rim), 0)
        seam = m.inc[:, m.rim].toarray()
        np.testing.assert_array_equal(seam.sum(axis=0), 0)
        for piece in (0, 1):
            rows = np.repeat(m.part == piece, 3)
            np.testing.assert_array_equal(abs(seam[rows]).sum(axis=0), 1)
        rng = np.random.default_rng(1140)
        n = m.inc.shape[1]
        x = rng.normal(size=n) + 1j * rng.normal(size=n)
        np.testing.assert_allclose(
            _cuts(m, x), len(m.copies) * (m.rhs.T @ x), rtol=1e-12, atol=1e-13
        )

    def test_images_and_radiation_before_solve(self):
        c = replace(SMALL, audit=False, degree=6)
        m = mesh(c)
        z = matrix(c, m)
        rng = np.random.default_rng(1982)
        x = rng.normal(size=(len(z), 2)) + 1j * rng.normal(size=(len(z), 2))
        # Include a current just crossing the seam, with no other active edges.
        x[:, 1] = 0
        x[m.rim, 1] = 1
        power = len(m.copies) * (x.conj().T @ ((z + z.conj().T) / 2) @ x)
        gram = radiation(c, m, x, polar=16, azimuth=48, order=6)
        np.testing.assert_allclose(gram, power, rtol=2e-6, atol=2e-11)

    def test_eighth_against_half(self):
        c = replace(SMALL, audit=False)
        a, _ = solve(c, mesh(c))
        b, _ = solve(c, mesh(c, half=True))
        np.testing.assert_allclose(a, b, atol=2e-10)

    def test_passive_contour(self):
        row = local(*next(cases()))
        self.assertGreater(row["weak_uW"], 2800)
        self.assertLess(row["boundary_uW"], -2800)
        self.assertAlmostEqual(row["flux_uW"], 5.235, delta=0.01)
        self.assertLess(row["line_delta"], 1e-8)

    def test_directional_multiport(self):
        low = measure("low", SMALL)
        high = measure("high", replace(SMALL, order=12))
        self.assertLess(high["base_raised_exchange"], 0.25 * low["base_raised_exchange"])
        self.assertLess(high["base_raised_exchange"], 2e-9)
        self.assertGreater(high["min_G_pS"], 60)
        self.assertLess(high["min_G_pS"], 90)
        self.assertLess(high["max_port_defect"], 1e-6)
        self.assertLess(abs(high["min_accepted_pW"] / high["min_mode_radiation_pW"] - 1), 0.001)
        self.assertGreater(abs(high["raised_rim_real_mA"]), 20)
        self.assertAlmostEqual(high["base_G_mS"], 42.66764, delta=0.0001)
        self.assertAlmostEqual(high["base_B_mS"], 11.97360, delta=0.0001)


if __name__ == "__main__":
    unittest.main()
