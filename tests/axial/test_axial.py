"""Numerical controls for the finite-jacket meridian, independent of far fields."""

from dataclasses import replace
from math import pi
import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.axial import _fronts
from antsolve.solvers.axial._meridian import (
    _Elements,
    _basis,
    _check_power,
    _connect,
    _energy,
    _line,
    grid,
    solve,
)
from antsolve.solvers.axial._types import Section


DIPOLE = Section(0.2032, 0.000315, 0.002, None, 0.000315, 0.00185, 0.0, 0.1016)
K = 2 * pi * 0.435 / DIPOLE.length
LIMIT = 4 << 30


def _metal(source_radius):
    return Section(0.5, 0.001, 0.002, source_radius, 0.00105, 0.0015, 0.0, 0.002)


class Meridian(unittest.TestCase):
    def test_grid(self):
        for section in (_metal(None), _metal(0.0005), _metal(0.001), DIPOLE):
            r, z, p, air_r, air_z = grid(section, K, 1)
            (seam,) = np.flatnonzero(np.diff(r) == 0)
            self.assertEqual(r[seam], section.radius)
            self.assertEqual(seam % p, 0)
            self.assertTrue((np.diff(r) >= 0).all())
            self.assertTrue((np.diff(z) > 0).all())
            re, ze, indices, cells = _connect(section, r, z, p)
            for value in (section.inner, section.outer, air_r):
                self.assertIn(value, re)
            for value in (section.span / 2, section.start, section.end, section.length / 2, air_z):
                self.assertIn(value, ze)
            self.assertTrue((indices[0] == 0).all())
            near = z <= section.span / 2
            far = z >= section.length / 2
            np.testing.assert_array_equal(indices[seam, far], indices[seam + 1, far])
            if section.source_radius is None:
                self.assertTrue((indices[seam, ~far] != indices[seam + 1, ~far]).all())
            else:
                self.assertIn(section.source_radius, re)
                np.testing.assert_array_equal(indices[seam, near], indices[seam + 1, near])
                self.assertTrue((indices[: seam + 1, ~(near | far)] == 0).all())
            # There is no free unknown present in the output grid that
            # lacks an equation in the assembled domain.
            np.testing.assert_array_equal(np.unique(cells), np.unique(indices))

    def test_regular_axis_and_stretch(self):
        # On one regular cell, Q=r² exactly. The other cell is a cubic
        # coordinate stretch. Direct integration gives the first moment.
        p = 3
        r = np.array([0.0, 1.0, 2.0])
        k, m = _line(r, p, 1.0, True)
        q = np.linspace(0, 1, p + 1) ** 2
        np.testing.assert_allclose(q @ k[0] @ q, 2, rtol=1e-13)
        np.testing.assert_allclose(q @ m[0] @ q, 0.25, rtol=1e-13)
        _, m = _line(r, p, 1.0, False)
        np.testing.assert_allclose(m[1].sum(), 1 - 2j, rtol=1e-13)
        _, _, v, d = _basis(p, p + 4)
        np.testing.assert_allclose(v.sum(axis=1), 1, atol=2e-14)
        np.testing.assert_allclose(d.sum(axis=1), 0, atol=2e-14)

    def test_positive_coat_form(self):
        # Q=(1+j) r² z. Over 1<=r<=2, 0<=z<=3, integrate
        # 2 (4 r z² + r³) dr dz on a single element.
        p = 3
        q = (1 + 1j) * np.linspace(1, 2, p + 1)[:, None] ** 2 * np.linspace(0, 3, p + 1)
        energy = _energy(
            np.ones((1, 1), bool),
            p,
            np.array([1.0, 2.0]),
            np.array([0.0, 3.0]),
            np.arange(q.size).reshape(1, 1, -1),
            torch.from_numpy(q.ravel()),
        )
        self.assertAlmostEqual(energy.item(), 2 * (4 * 1.5 * 9 + 15 / 4 * 3), places=11)

    def test_vacuum_wave_through_two_stretched_coordinates(self):
        # Supply the exact outer flux of Q = r² cos(z) at k=1. Its analytic
        # continuation into the two-coordinate corner tests the stretch of
        # the radial metric as well as the choice of outgoing phase.
        def stretch(x):
            return x - 8j * np.maximum(x - 0.5, 0) ** 3

        def error(n):
            p = 3
            edges = np.linspace(0, 1, n + 1)
            axis = np.linspace(0, 1, n * p + 1)
            labels = np.arange(len(axis) ** 2).reshape(len(axis), -1)
            labels[0] = 0
            pos = p * np.arange(n)[:, None] + np.arange(p + 1)
            cells = labels[pos[:, None, :, None], pos[None, :, None, :]].reshape(n, n, -1)

            x, w, v, _ = _basis(p, 12)
            t = (np.arange(n)[:, None] + x) / n
            jac = (1 - 24j * np.maximum(t - 0.5, 0) ** 2) / n
            side = (2 * np.cos(stretch(t)) * jac * w) @ v
            cap = -np.sin(stretch(1.0)) * stretch(t) * jac * w
            top = cap @ v
            top[0, 1:] = (cap[0] * x) @ v[:, 1:] * p / np.arange(1, p + 1)
            rhs = np.zeros(labels.size, complex)
            np.add.at(rhs, labels[-1, pos], side)
            np.add.at(rhs, labels[pos, -1], top)
            rhs[0] = 0

            forms = _Elements(
                Section(1.0, 0.1, 0.2),
                1.0,
                edges,
                edges,
                p,
                0.5,
                0.5,
                torch.tensor(1 + 0j, dtype=torch.complex128),
            )
            values = _fronts.solve(cells, torch.from_numpy(rhs), forms, 0, LIMIT, None)
            exact = stretch(axis[:, None]) ** 2 * np.cos(stretch(axis))
            return np.max(abs(values.numpy()[labels] - exact)) / np.max(abs(exact))

        coarse, fine = error(8), error(16)
        self.assertLess(fine, coarse / 8)
        self.assertLess(fine, 1e-3)

    def test_fronts_against_full_complex_system(self):
        # Irregular synthetic domain includes a cutout, fixed nodes,
        # and several groups with no active cells.
        rng = np.random.default_rng(123)
        shape = (8, 9)
        idx = np.arange(9 * 10).reshape(9, 10)
        idx[0] = 0
        cells = np.stack((idx[:-1, :-1], idx[1:, :-1], idx[:-1, 1:], idx[1:, 1:]), -1)
        cells[:4, 4:] = 0
        raw = rng.normal(size=(*shape, 4, 4)) + 1j * rng.normal(size=(*shape, 4, 4))
        a = raw + raw.swapaxes(-1, -2) + 10 * np.eye(4)
        active = np.unique(cells)[1:]
        rhs = np.zeros(idx.size, dtype=np.complex128)
        rhs[active] = rng.normal(size=len(active))
        full = np.zeros((idx.size, idx.size), complex)
        np.add.at(full, (cells[..., None], cells[..., None, :]), a)
        wanted = np.linalg.solve(full[np.ix_(active, active)], rhs[active])

        def elements(r, z):
            return torch.from_numpy(a[r, z].reshape(-1, 4, 4))

        field = _fronts.solve(cells, torch.from_numpy(rhs), elements, 0, LIMIT, None)
        np.testing.assert_allclose(field.numpy()[active], wanted, rtol=1e-12, atol=1e-14)

    def test_material_work_and_derivative(self):
        # Finite FEM control in experiments/physics/jacket/power.csv.
        eps = torch.tensor(2.3 - 0.1j, dtype=torch.complex128, requires_grad=True)
        f = solve(DIPOLE, K, eps, 1, LIMIT)
        self.assertEqual(f.q.shape, (len(f.r), len(f.z)))
        self.assertEqual(f.q.dtype, torch.complex128)
        self.assertLess(abs(f.current.real.item() / (2 * 6.363603791e-3) - 1), 0.003)
        self.assertLess(abs(f.heat.item() / 0.3851960246e-3 - 1), 0.005)
        (grad,) = torch.autograd.grad(f.current.real, eps)
        self.assertLess(
            abs(grad.item().conjugate() / (-0.005193154201 - 0.005200842385j) - 1), 0.005
        )

    def test_transparent_layer_has_a_derivative(self):
        eps = torch.tensor(1 + 0j, dtype=torch.complex128)
        with torch.autograd.forward_ad.dual_level():
            live = torch.autograd.forward_ad.make_dual(eps, -1j * torch.ones_like(eps))
            f = solve(DIPOLE, K, live, 1, LIMIT)
            _, current = torch.autograd.forward_ad.unpack_dual(f.current)
            zero, heat = torch.autograd.forward_ad.unpack_dual(f.heat)
            self.assertGreater(abs(current.item()), 0.001)
            self.assertEqual(zero.item(), 0)
            self.assertGreater(heat.item(), 0)

    def test_material_sampling_uses_occupied_cells(self):
        long = replace(_metal(None), end=0.25)
        short = replace(long, end=0.003)
        for value in (100 + 0j, 2 - 100j):
            eps = torch.tensor(value, dtype=torch.complex128)
            with self.assertRaisesRegex(ValueError, "jacket cell width"):
                solve(long, 6.0, eps, 1, LIMIT)
            r, z, p, ar, az = grid(short, 6.0, 1)
            re, ze, _, _ = _connect(short, r, z, p)
            layers = _Elements(short, 6.0, re, ze, p, ar, az, eps)
            self.assertTrue(layers.coat.any())

    def test_nearly_coincident_jacket_and_feed_edges(self):
        # The stations are distinct in double precision, but the axial
        # sliver destroys accuracy in the uncondensed equations.
        sliver = replace(DIPOLE, start=DIPOLE.span / 2 + 1e-13)
        eps = torch.tensor(2.3 - 0.1j, dtype=torch.complex128)
        with self.assertRaisesRegex(ArithmeticError, "residual"):
            solve(sliver, K, eps, 1, LIMIT)

    def test_power_limits_before_voltage_scaling(self):
        def check(current, heat):
            _check_power(
                torch.tensor(current, dtype=torch.complex128),
                torch.tensor(heat, dtype=torch.float64),
            )

        check(1 + 100j, 0.50045)
        for current, heat in (
            (1 + 100j, 0.50055),
            (-1e-12 + 1j, 0),
            (0.1, -1e-12),
            (0.1, np.nan),
            (np.inf, 0),
        ):
            with self.subTest(current=current, heat=heat), self.assertRaises(ArithmeticError):
                check(current, heat)

    def test_invalid_mesh_or_budget(self):
        eps = torch.tensor(1 + 0j, dtype=torch.complex128)
        for level in (0, 4, True, 1.0):
            with self.assertRaises(ValueError):
                grid(DIPOLE, K, level)
        with self.assertRaises(ValueError):
            grid(replace(DIPOLE, inner=np.nextafter(DIPOLE.radius, np.inf)), K, 1)
        with patch.object(_fronts, "solve", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "limit_bytes"):
                solve(DIPOLE, K, eps, 1, 100)
            with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
                solve(DIPOLE, K, eps, 1, LIMIT, max_matrix_bytes=100)
