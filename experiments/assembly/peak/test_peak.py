"""Small independent checks of the interior, jumps and alternative wire kernel."""

import unittest

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre

from ...physics.peak import model
from ...physics.peak.surface import FACES
from .compare import HERE, change, read, z
from .interior import Interior, _cross_mass, _weights
from .study import at_frequency, configuration, drive, reduced, run


def plane_wave(p, k, eps):
    """Fit n×H and −n×E/eta and test E, eta H by direct face sampling."""
    t, w = roots_legendre(10)

    def fit(basis, magnetic):
        gram = np.zeros((basis.n, basis.n))
        rhs = np.zeros(basis.n, complex)
        target = np.zeros_like(rhs)
        for face, (normal, high) in enumerate(FACES):
            n = np.eye(3)[normal] * (2 * high - 1)
            nodes, weights, polynomials = [], [], []
            for d, x in enumerate(p.axes):
                if d == normal:
                    nodes.append(x[[0 if high == 0 else -1]])
                    weights.append(np.ones(1))
                    polynomials.append(np.ones((1, 1)))
                else:
                    length = np.diff(x)
                    nodes.append((x[:-1, None] + length[:, None] * (1 + t) / 2).ravel())
                    weights.append((w * length[:, None] / 2).ravel())
                    polynomials.append(np.kron(np.eye(len(length)), legvander(t, p.p)))
            position = np.meshgrid(*nodes, indexing="ij")[0].ravel()
            area = np.kron(weights[0], np.kron(weights[1], weights[2]))
            e = np.exp(-1j * k * np.sqrt(eps) * position)[:, None] * np.array([0.0, 0.0, 1.0])
            h = np.sqrt(eps) * np.cross([1.0, 0.0, 0.0], e)
            current = -np.cross(n, e) if magnetic else np.cross(n, h)
            for g in basis.pieces[3 * face : 3 * face + 2]:
                x, y, z = [
                    v[:, idx] if i != normal else v
                    for i, (v, idx) in enumerate(zip(polynomials, g.ids))
                ]
                data = np.kron(x, np.kron(y, z)) @ g.matrix
                test = data.T * area
                gram += test @ data
                rhs += test @ current[:, g.component] / model.ETA
                target += test @ (h if magnetic else e)[:, g.component]
        return np.linalg.solve(gram, rhs), target

    return fit(p.j, False), fit(p.m, True)


class Hybrid(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.surface, p = configuration("uniform")
        cls.fem = Interior(cls.surface, p)

    def test_counts_and_resonance_guard(self):
        vectors = self.fem.wavevectors
        self.assertEqual(np.count_nonzero(vectors), 905)
        self.assertEqual(self.surface.j.n + self.surface.m.n, 384)
        self.assertAlmostEqual(np.linalg.norm(vectors[0]), np.pi, places=6)
        # At least two nonzero spatial components support a transverse mode.
        mode = next(q for q in vectors if np.count_nonzero(q) == 2)
        with self.assertRaisesRegex(ValueError, "cavity resonance"):
            self.fem.reaction(np.linalg.norm(mode), 1.0)

    def test_interior_trace_and_both_jumps(self):
        k, eps = 0.4, 2.0
        (j, e), (m, h) = plane_wave(self.surface, k, eps)
        for actual, expected in (
            (self.fem.reaction(k, eps) @ j, e),
            (2 * self.fem.half_jump @ m, -e),
            (-2 * self.fem.half_jump.T @ j, h),
        ):
            self.assertLess(np.linalg.norm(actual - expected) / np.linalg.norm(expected), 1e-6)

    def test_lossless_interior_supplies_no_real_work(self):
        n = self.surface.j.n + self.surface.m.n
        exterior = np.zeros((n, n), complex)
        for eps in (1.0, 2.0):
            interior = self.fem.matrix(exterior, model.K, eps)
            real_work = (interior + interior.conj().T) / 2
            self.assertLess(np.linalg.norm(real_work) / np.linalg.norm(interior), 1e-13)

    def test_coupled_solve_reproduces_saved_baseline(self):
        saved = {
            int(row["eps"]): row
            for row in read(HERE / "sweep.csv")
            if row["n"] == "26" and row["method"] == "hybrid" and row["wire"] == "ring"
        }
        rows = list(run(26, ["uniform"]))
        self.assertEqual([r["eps"] for r in rows], [1, 2])
        for row in rows:
            baseline = saved[row["eps"]]
            self.assertLess(abs(z(row) - z(baseline)), 1e-4)
            self.assertLess(abs(change(row) - change(baseline)), 1e-4)
            self.assertLess(abs(row["imbalance"]), 1e-7)

    def test_exact_transfer_of_coarse_modes_to_finer_cells(self):
        y = self.surface.axes[1]
        cut, p = configuration("local-y")
        split = cut.axes[1]
        overlap = _cross_mass(split, p, y, 4)
        reverse = _cross_mass(y, 4, split, p)
        projection = overlap / _weights(split, p)[:, None]
        np.testing.assert_allclose(reverse @ projection, np.diag(_weights(y, 4)), atol=1e-14)
        # The linear function joining −1 and 1 has a known affine expansion in each cell.
        coeff = projection[:, 1].reshape(-1, p + 1)
        slope = np.diff(split) / (y[-1] - y[0])
        np.testing.assert_allclose(coeff[:, 1], slope, atol=1e-14)
        np.testing.assert_allclose(coeff[:, 0], 2 * split[:-1] / y[-1] - 1 + slope, atol=1e-14)

    def test_reduced_wire_from_real_space(self):
        # Autocorrelation and derivative autocorrelation of a triangular current.
        with at_frequency(255.8333333333) as wire:
            length, a, k = wire.half_length_m, wire.radius_m, wire.k
            t, w = roots_legendre(50)
            total = 0j
            bounds = np.arcsinh(np.array([0.0, 1.0, 2.0]) * length / a)
            for i in (0, 1):
                span = bounds[i + 1] - bounds[i]
                u = bounds[i] + (1 + t) * span / 2
                v = a * np.sinh(u) / length
                c = 2 / 3 - v**2 + v**3 / 2 if i == 0 else (2 - v) ** 3 / 6
                d = 2 - 3 * v if i == 0 else v - 2
                total += (
                    span
                    / 2
                    * (w @ ((c - d / (k * length) ** 2) * np.exp(-1j * k * a * np.cosh(u))))
                )
            expected = 1j * k * length * model.ETA / (2 * np.pi) * total
            np.testing.assert_allclose(reduced(wire)[0, 0], expected, rtol=1e-8)
            self.assertAlmostEqual(drive(wire, 0.010)[0], 0.995)
