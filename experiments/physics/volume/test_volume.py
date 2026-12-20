"""Small independent checks for the volume experiment. No production solver."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from .hertz import electrostatic, incident, reaction, series
from .sensitivity import automatic, directional, recipe, reciprocal
from .sphere import efficiencies, fractions, mixture
from .vie import Cube
from .wave import _sources, far, fluxes, outside, plane, powers, probe


K = 6.283185308 * 299.792458 / 299.8


class VolumeChecks(unittest.TestCase):
    def test_distributional_self_and_subdivision(self):
        c = Cube(1, 1, 0)
        assert_allclose(c.green(), -np.eye(3) / 3, atol=2e-12, rtol=0)
        _, e = c.solve(plane(c), 1)
        assert_allclose(e, [[0.75, 0, 0]], atol=2e-12, rtol=0)

        # A coarse pulse and test are exact sums of their children,
        # including all face-, edge- and corner-adjacent interactions.
        coarse, fine = Cube(2, 0.24, K), Cube(4, 0.24, K)
        p = np.repeat(np.eye(24).reshape(2, 2, 2, 3, 24), 2, axis=0)
        p = p.repeat(2, 1).repeat(2, 2).reshape(-1, 24)
        assert_allclose(p.T @ fine.green() @ p / 8, coarse.green(), atol=4e-12, rtol=0)

    def test_disjoint_dyadic_by_direct_six_dimensional_rule(self):
        # Physical dyadic between two non-touching unit cubes. This avoids
        # both integration by parts and the tent convolution used in G.
        k = 0.43
        c = Cube(3, 3, k)
        a, b = 18, 3  # center difference (2,-1,0)
        t, w = _sources(7)
        d = c.points[a] - c.points[b] + t[:, None] - t
        r = np.linalg.norm(d, axis=-1)
        u = d / r[..., None]
        q = k * r
        g = np.outer(w, w) * np.exp(-1j * q) / (4 * np.pi * r**3)
        first = np.sum(g * (q**2 - 1 - 1j * q))
        second = np.einsum("ij,ija,ijb->ab", g * (3 + 3j * q - q**2), u, u)
        actual = c.green().reshape(27, 3, 27, 3)[a, :, b]
        assert_allclose(actual, np.eye(3) * first + second, atol=2e-11, rtol=0)

    def test_both_polarizations_fft_and_reciprocity(self):
        c = Cube(4, 0.08, K)
        inc = np.stack([plane(c), plane(c, field=(0, 1, 0))], axis=-1)
        m, e = c.solve(inc, 1 - 0.2j)
        fs = [far(c, m[..., j], [[0, 0, 1], [0, 0, -1]]) for j in range(2)]
        assert_allclose(fs[0], fs[1][:, [1, 0, 2]], atol=1e-17, rtol=0)
        assert_allclose(fs[0][:, 1], 0, atol=1e-17)
        assert_allclose(c.solve(inc, 1 - 0.2j, method="fft")[1], e, atol=4e-11, rtol=0)

        inc[..., 1] = plane(c, (-0.6, 0, -0.8), (0.8, 0, -0.6))
        chi, _ = recipe(c)
        chi[::7] = 0
        m, e = c.solve(inc, chi)
        assert_allclose(m[::7], 0)
        r = inc.reshape(-1, 2).T @ m.reshape(-1, 2)
        assert_allclose(r, r.T, rtol=5e-14, atol=0)
        assert_allclose(c.solve(inc, 0)[1], inc)

    def test_volume_loss_and_exterior_flux(self):
        c = Cube(4, 0.08, K)
        inc, chi = plane(c), 1 - 0.2j
        m, e = c.solve(inc, chi)
        ext, loss, scat = powers(c, chi, inc, (m, e))
        self.assertGreater(loss, 0)
        self.assertGreater(scat, 0)
        assert_allclose(ext, loss + scat, rtol=1e-12)
        assert_allclose(fluxes(c, m, 0.16, 10, 3), [scat, loss], rtol=1e-8)
        receiver = [0.08, 0.015, 0.001]
        ref = np.array(outside(c, m, receiver, 7))[:, 0]
        assert_allclose(probe(c, m, receiver, 4), ref, rtol=2e-8)
        with self.assertRaises(ValueError):
            probe(c, m, [0, 0, 0])

    def test_independent_sphere_cross_sections(self):
        eps = 2 - 0.2j
        rayleigh = (eps - 1) / (eps + 2)
        x = 1e-3
        assert_allclose(
            efficiencies(x, eps)[1:],
            [-4 * x * rayleigh.imag, 8 / 3 * x**4 * abs(rayleigh) ** 2],
            rtol=1e-6,
        )
        x, a = 1.3, 0.04
        c = Cube(8, 2 * a, x / a)
        chi, inc = mixture(c, eps, fractions(c, 10)), plane(c)
        m, e = c.solve(inc, chi)
        qs = np.array(powers(c, chi, inc, (m, e))) * (2 * c.eta / (np.pi * a**2))
        assert_allclose(qs, efficiencies(x, eps), rtol=0.05)
        assert_allclose(qs[0], qs[1] + qs[2], rtol=1e-9)

    def test_material_derivatives_even_at_vacuum_cells(self):
        c = Cube(4, 0.08, K)
        chi, _ = recipe(c)
        chi[::5] = 0
        for a, b in zip(reciprocal(c, chi), automatic(c, chi)):
            assert_allclose(a, b, atol=2e-13 * np.max(abs(a)), rtol=0)
        _, predicted, observed = directional(c)
        assert_allclose(predicted, observed, rtol=2e-8)

    def test_external_dipole_and_material_slope(self):
        eps, a, gap = 2 - 0.2j, 0.04, 0.034
        assert_allclose(
            series(0.01, a, gap, eps, 24), electrostatic(a, gap, eps), rtol=4e-7
        )
        c = Cube(8, 2 * a, K)
        inc = incident(c, gap, 4)
        phi = fractions(c, 10)
        slope = mixture(c, eps, phi, derivative=True)
        chi = mixture(c, eps, phi)
        g, dg = reaction(c, chi, slope, inc)
        assert_allclose(g, series(K, a, gap, eps), rtol=0.04)
        m, _ = c.solve(inc, chi)
        for j, axis in enumerate((2, 0)):
            e, _ = probe(c, m[..., j], [0, 0, a + gap], 4)
            assert_allclose(e[axis], g[j], rtol=2e-8)
        step = 1e-4
        gp, gm = [
            reaction(c, mixture(c, eps + d, phi), slope, inc)[0] for d in (step, -step)
        ]
        assert_allclose(dg, (gp - gm) / (2 * step), rtol=3e-8)


if __name__ == "__main__":
    unittest.main()
