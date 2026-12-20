"""Independent symmetric reduction, nested grids and global far-field phase."""

import unittest

import numpy as np
from scipy import special

from ..clearance import model as centered
from . import model, sheet, tube

QUAD = dict(axial=64, around=8, order=9)


class TestOffsetTube(unittest.TestCase):
    def test_centered(self):
        # Only one of the four sectors survives when both mirrors are restored.
        d = 0.07
        y, z = sheet.knots(8), sheet.knots(6)
        z_axis = np.array([0.0, 0.0, 1.0])
        full = model.Model(y, z, 12, 2, axis=z_axis, center=np.zeros(3))
        sol = full.solve(d, **QUAD)["prediction"]
        ref = centered.run(centered.grid(8, 6, focus=False), 6, 2, d)
        np.testing.assert_allclose(sol.z, ref.z, rtol=1e-8)
        norms = [np.linalg.norm(j) for _, j in sol.sheet_currents]
        self.assertTrue(norms[1] > 0.001)
        self.assertLess(sum(norms[i] for i in [0, 2, 3]), 1e-11)

    def test_transfer(self):
        d = 0.12
        y, z = sheet.knots(6), sheet.knots(8)
        a, b = y[[0, 2, 3]], z[::2]
        fine = model.mutual(8, 1, y, z, d, **QUAD)
        projected = fine @ sheet.prolongation(y, z, a, b)
        direct = model.mutual(8, 1, a, b, d, **QUAD)
        np.testing.assert_allclose(projected, direct, rtol=2e-7, atol=2e-7)

    def test_offset(self):
        y, z = sheet.knots(8), sheet.knots(10)
        s = model.Model(y, z, 12, 1).solve(model.GAP, **QUAD)["prediction"]
        self.assertTrue(all(np.linalg.norm(j) > 1e-4 for _, j in s.sheet_currents))
        p, q = s.power()
        self.assertLess(abs(q / p - 1), 2e-8)
        # Translate both sources 4 cm along -x, leaving the currents unchanged.
        # The outgoing electric field acquires the same negative phase on both.
        before = s.observe()
        s.center = s.center - np.array((0.04 / model.L, 0, 0))
        s.gap += 0.04
        after = s.observe()
        phase = np.exp(-1j * model.K * model.RAY[0] * 0.04 / model.L)
        np.testing.assert_allclose(after[1:], phase * before[1:], rtol=2e-13)

    def test_absolute_field(self):
        # One axial semicircle, with independent closed-form axial and ring transforms.
        n, m = 8, 1
        current = np.zeros((2 * m + 1) * (2 * n + 1), complex)
        current[0] = 1
        solution = model.Solution(1, n, m, current, [], model.GAP, tube.AXIS, tube.CENTER)
        along = model.RAY @ tube.AXIS
        q = model.K * along
        value = -1j * model.ETA * model.K / 4 * special.j1(q) / q
        value *= special.j0(model.K * tube.RHO * np.sqrt(1 - along**2))
        value *= np.exp(1j * model.K * (model.RAY @ tube.CENTER))
        expected = value * (np.array([model.P, model.Q]) @ tube.AXIS)
        np.testing.assert_allclose(solution.observe()[1:], expected, rtol=2e-13)

    def test_arbitrary_currents(self):
        # Exercise modes outside the symmetric reduction, including uniform loops.
        n, m = 8, 2
        z, _ = tube.equation(n, m)
        rng = np.random.default_rng(76)
        current = rng.normal(size=(len(z), 2)) @ [1, 1j]
        current.reshape(-1, 2 * n + 1)[:, n:] *= 10
        sol = model.Solution(1, n, m, current, [], model.GAP, tube.AXIS, tube.CENTER)
        expected = np.vdot(current, z @ current).real / 2
        self.assertLess(abs(sol.power()[1] / expected - 1), 1e-7)


if __name__ == "__main__":
    unittest.main()
