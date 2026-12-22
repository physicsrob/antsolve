"""Solve through all three surface representations in the same free-space model."""

from unittest import TestCase
from unittest.mock import patch

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, cube, round_dipole, sheet
from .test_solve import N, P
from antsolve.solvers.joint.types import ETA
from math import pi


def fixture(reverse=False):
    wire = round_dipole((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.024, arm=4, parts=2, m=1)
    flat = sheet((-0.15, 0, 0), 0.4, 2)
    other = Port(flat, [[0.0, 0.0, 2.5]] * len(flat.triangles))
    a = cube((-0.08, 0.02, 0.15), 0.08, 1)
    b = cube((-0.06, -0.015, 0.05), 0.08, 1)
    return DefaultSolver().prepare_surfaces(
        (other, wire) if reverse else (wire, other),
        solids=(b, a) if reverse else (a, b),
        frequency_hz=3e8,
        order=8,
        mutual_order=5,
        conductivity=(None, 58e6) if reverse else (58e6, None),
    )


EPS = (2 - 0.2j, 3 - 0.1j)


class MixedSystem(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prepared = fixture()

    def test_multiple_drives_in_one_solve(self):
        system = self.prepared
        voltages = ((1, 0), (0, 1), (1, 0.6j))
        with patch("torch.linalg.solve", wraps=torch.linalg.solve) as shared:
            x, y, combined = system.solve_drives(voltages, epsilon_r=EPS)
            self.assertEqual(shared.call_count, 1)
        self.assertEqual(len(combined.currents), 4)
        torch.testing.assert_close(x.current[1], y.current[0], rtol=2e-9, atol=1e-12)
        torch.testing.assert_close(x.current + 0.6j * y.current, combined.current)
        direct = system.solve(voltage=voltages[-1], epsilon_r=EPS)
        torch.testing.assert_close(
            combined.absorbed_powers(order=6), direct.absorbed_powers(order=6)
        )
        torch.testing.assert_close(combined.conductor_losses, direct.conductor_losses)
        observed = direct.far_field([N])[0] @ P.to(torch.complex128)
        rx = system.solve(voltage=0, incident=(N, P), epsilon_r=EPS)
        expected = (-1j * rx.k * ETA / (4 * pi)) * (direct.voltage @ rx.current)
        torch.testing.assert_close(observed, expected, rtol=1e-8, atol=1e-12)
        work = (
            combined.radiated_power(order=10)
            + combined.absorbed_power(order=10)
            + combined.conductor_losses.sum()
        )
        self.assertLess(abs((work / combined.accepted_power).item() - 1), 1e-5)
        self.assertGreater(combined.conductor_losses[0], 0)
        self.assertEqual(combined.conductor_losses[1], 0)

    def test_swap_and_remove(self):
        system = self.prepared
        other = fixture(True)
        reversed_eps = EPS[::-1]
        tx = system.solve(voltage=(1, 0), epsilon_r=EPS)
        rx = other.solve(voltage=(0, 1), epsilon_r=reversed_eps)
        torch.testing.assert_close(tx.current, rx.current.flip(0), rtol=1e-9, atol=1e-11)
        torch.testing.assert_close(tx.absorbed_powers(), rx.absorbed_powers().flip(0))
        torch.testing.assert_close(tx.far_field([N]), rx.far_field([N]))
        for i, eps in enumerate(EPS):
            y1 = system.without_solid(1 - i).admittance_matrix(epsilon_r=eps)
            y2 = other.without_solid(i).admittance_matrix(epsilon_r=eps)
            torch.testing.assert_close(y1, y2.flip((0, 1)))
        torch.testing.assert_close(
            system.without_solid().admittance_matrix(),
            system.without_solid(0).without_solid(0).admittance_matrix(),
        )

    def test_translation_of_driven_conductor(self):
        def measure(s, x, reverse=False):
            shifts = [(x, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0)]
            if reverse:
                shifts[1], shifts[0] = shifts[0], shifts[1]
            y = s.admittance_matrix(epsilon_r=EPS[::-1] if reverse else EPS, shifts=shifts)
            return y[0, 1].imag

        x = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        (a,) = torch.autograd.grad(measure(self.prepared, x), x)
        (b,) = torch.autograd.grad(measure(fixture(True), x, True), x)
        h = 2e-6
        diff = (measure(self.prepared, h) - measure(self.prepared, -h)) / (2 * h)
        torch.testing.assert_close(a, b, rtol=1e-7, atol=1e-9)
        torch.testing.assert_close(a, diff, rtol=2e-5, atol=1e-9)

    def test_limits(self):
        for eps in (2, [1, 1 + 2j], [3], [[1, 2]], [2, float("inf")]):
            with self.assertRaisesRegex(ValueError, "epsilon_r"):
                self.prepared.admittance_matrix(epsilon_r=eps)
        with self.assertRaises(ValueError):
            self.prepared.without_solid(2)
        for drives in ([1, 0], [(0, 0)], [(1, 0), (0, 0)], [[1, 2, 3]], [(1, float("inf"))]):
            with self.assertRaisesRegex(ValueError, "voltages"):
                self.prepared.solve_drives(drives, epsilon_r=EPS)

    def test_passive_conductor_order_and_legacy_sheets(self):
        wire = round_dipole((0, 0, -0.1), (0, 0, 0.1), 0.002, 0.024, arm=3, parts=2, m=1)
        support = round_dipole((0, 0.07, -0.1), (0, 0.07, 0.1), 0.005, 0.024, arm=3, parts=2, m=1)
        plate = sheet((-0.15, 0, 0), 0.4, 2)
        metal = (support.surface, plate)
        options = dict(frequency_hz=3e8, order=8, mutual_order=5, conductivity=(None, 58e6, None))
        solver = DefaultSolver()
        new = solver.solve_surfaces(wire, passive_metals=metal, **options)
        system = solver.prepare_surfaces(wire, sheets=metal, **options)
        old = system.solve()
        torch.testing.assert_close(new.impedance, old.impedance)
        self.assertGreater(new.conductor_losses[1], 0)
        self.assertEqual(new.conductor_losses[[0, 2]].sum(), 0)
        with patch("antsolve.solvers.joint.curved.matrix", side_effect=AssertionError):
            bare = system.without_passive_metals().solve()
            torch.testing.assert_close(old.impedance, system.solve().impedance)
        self.assertEqual(len(bare.currents), 1)
        self.assertEqual(bare.conductor_losses.shape, (1,))
        self.assertGreater(abs(new.impedance - bare.impedance), 1e-4)
        with self.assertRaisesRegex(ValueError, "passive_metals"):
            solver.prepare_surfaces(wire, sheets=(plate,), passive_metals=metal, **options)
