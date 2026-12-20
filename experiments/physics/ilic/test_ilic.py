"""Independent focused tests for the Fig. 6 calculation."""

import csv
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose
from scipy.special import roots_legendre

from ..cube.check_fields import direct
from ..volume.vie import Cube
from .gaussian import Grid, Kernel
from .radiation import radiated
from .solve import mesh, solve
from .study import sample
from .wire import arm_transform, coupling, geometry, point_matrix, tube


class IlicChecks(unittest.TestCase):
    def test_uniform_subspace_vs_duffy_fft(self):
        # Project the new kernel to its constant modes and compare to the
        # 3-D convolution with Duffy quadrature, which uses no symmetries in E.
        x = np.linspace(0, 1, 5)
        grid = Grid(x + 0.01, x[:3], x[:3])
        rng = np.random.default_rng(314)
        e = np.zeros((3,) + grid.shape, complex)
        e[:, ::2, ::2, ::2] = rng.standard_normal((3, 4, 2, 2, 2)) @ [1.0, 1j]
        p = e[:, ::2, ::2, ::2]
        f = np.concatenate((p[:, :, ::-1] * np.array([1, -1, 1])[:, None, None, None], p), axis=2)
        f = np.concatenate(
            (f[:, :, :, ::-1] * np.array([-1, -1, 1])[:, None, None, None], f), axis=3
        )
        k = 6.0
        expected = Cube(4, 1, k).apply(f.transpose(1, 2, 3, 0))[:, 2:, 2:].transpose(3, 0, 1, 2)
        actual = Kernel(grid, k, 11).apply(e)[:, ::2, ::2, ::2]
        assert_allclose(actual, expected, atol=5e-9, rtol=0)

    def test_closed_form_arm_transform_and_tail(self):
        q = np.array([0, 0.1, 1.2, 3.5, 10.25, 27.5, 80.0])
        t, w = roots_legendre(88)
        u = (t + 1) / 2
        arms = (1 - u)[:, None] * np.polynomial.legendre.legvander(t, 7)
        expected = (np.cos(np.outer(q, u)) * w) @ arms
        assert_allclose(arm_transform(q, 8), expected, rtol=0, atol=4e-14)
        p = geometry(10 + 26 * 590 / 60)
        drive = (-1.0) ** np.arange(6)

        def impedance(cutoff):
            return 1 / (drive @ np.linalg.solve(point_matrix(p, 6, cutoff), drive))

        assert_allclose(impedance(32768), impedance(65536), rtol=0, atol=1e-6)

    def test_linear_subdivision_and_reciprocity(self):
        # Restrict each parent linear polynomial to two half intervals.
        x = np.array([0.01, 0.056, 1.01])
        y = np.array([0, 0.018, 0.5])
        z = np.array([0, 0.45, 0.5])

        def split(a):
            return np.sort(np.r_[a, (a[:-1] + a[1:]) / 2])

        t = np.sqrt(3) / 2
        child = np.array([[1, -t], [0, 0.5], [1, t], [0, 0.5]]) / np.sqrt(2)
        p = np.kron(np.eye(2), child)
        expand = np.kron(p, np.kron(p, p))
        coarse = Kernel(Grid(x, y, z), 5.8, 10)
        fine = Kernel(Grid(split(x), split(y), split(z)), 5.8, 10)
        a, b = np.random.default_rng(7).normal(size=(2, 3, 64))
        value = coarse.apply(a)
        assert_allclose((b * value).sum(), (a * coarse.apply(b)).sum(), atol=1e-10)
        assert_allclose(value, fine.apply(a @ expand.T) @ expand, rtol=0, atol=1e-8)

    def test_projection_vs_direct_rings(self):
        dipole = geometry(265 + 2 / 3)
        c = np.array([1j, 1.25, -0.4j, 0.3, -0.5])
        grid = Grid(np.array([0.12, 0.15]), np.array([0.02, 0.05]), np.array([0.27, 0.30]))
        projection = coupling(dipole, grid, len(c)) @ c
        q, w = roots_legendre(7)
        u = 0.015 * (q + 1)
        cloud = np.stack(np.meshgrid(u, u, u, indexing="ij"), -1).reshape(-1, 3)
        spatial = direct(
            SimpleNamespace(dipole=dipole, c=c),
            cloud + [0.12, 0.02, 0.27],
            around=5,
            axial_count=128,
        )
        basis = np.stack((w, np.sqrt(3) * w * q)) * np.sqrt(0.03) / 2
        expected = 2 * np.einsum(
            "pa,qb,rc,abcd->dpqr", basis, basis, basis, spatial.reshape(7, 7, 7, 3)
        )
        assert_allclose(projection, expected, atol=2e-9, rtol=1e-8)

    def test_loaded_power_and_bare_slope(self):
        dipole = geometry(147 + 2 / 3)
        grid = mesh(4)
        kernel = Kernel(grid, dipole.k, 9)
        c = coupling(dipole, grid, 24)

        def run(chi):
            return solve(dipole, kernel, c, modes=48, cutoff=1024, chi=chi, rtol=1e-10)

        for chi in (1, 1 - 0.15j):
            result = run(chi)
            self.assertLess(result.residual, 1e-10)
            accepted = (0.5 / result.loaded).real
            loss = -chi.imag * dipole.k / (2 * tube.ETA) * np.linalg.norm(result.field) ** 2
            output = radiated(dipole, grid, result, chi=chi)
            assert_allclose(accepted, output + loss, rtol=1e-7)
        step = 1e-4
        measured = (run(step).loaded - run(-step).loaded) / (2 * step)
        assert_allclose(measured, result.slope, rtol=1e-7)
        assert_allclose(run(0).loaded, result.bare, rtol=1e-14)

    def test_direct_and_distributed_in_one_run(self):
        # Exercise the two independent current bases on the same spatial grid.
        point, broad = sample(26, 4, ("p6", "10mm"), coupled=24, modes=48, cutoff=1024)
        assert_allclose(
            [point["loaded_r"], point["loaded_x"]],
            [2240.2867188, -501.04116921],
            atol=1e-4,
            rtol=0,
        )
        self.assertLess(point["power_relative"], 1e-7)
        self.assertLess(broad["power_relative"], 1e-7)

    def test_saved_port_differences(self):
        # Subtract before rounding. A sign error or substituting 1/ΔZ for ΔY
        # can look plausible when only the resistance peak is inspected.
        with Path(__file__).with_name("loaded.csv").open() as stream:
            rows = list(csv.DictReader(stream))

        def values(name):
            return np.array([float(r[name]) for r in rows])

        primary = {(r["n"], r["level"]) for r in rows if r["drive"] == "p6"}
        for n in (14, 19, 25, 26, 27, 40):
            self.assertIn((str(n), "8"), primary)
        z = values("loaded_r") + 1j * values("loaded_x")
        z0 = values("bare_r") + 1j * values("bare_x")
        dz = values("delta_r") + 1j * values("delta_x")
        dy = values("delta_g_us") + 1j * values("delta_b_us")
        assert_allclose(dz, z - z0, atol=2e-7, rtol=1e-9)
        assert_allclose(dy, 1e6 * (1 / z - 1 / z0), atol=2e-6, rtol=1e-9)
        assert_allclose(values("accepted_mw"), (500 / z).real, rtol=2e-10)
        self.assertLess(values("residual").max(), 1e-8)
        self.assertLess(values("power_relative").max(), 2e-6)


if __name__ == "__main__":
    unittest.main()
