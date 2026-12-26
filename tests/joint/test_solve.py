"""Exercise one small fully coupled solve using only the installed backend."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, cube, dipole, sheet, surface
from antsolve.solvers.joint.types import ETA
from .fixtures import tile

HZ = 299792458.0
N = torch.tensor([2.0, -1.0, 2.0], dtype=torch.float64) / 3
P = torch.tensor([-4.0, 2.0, 5.0], dtype=torch.float64) / np.sqrt(45)
Q = torch.tensor([1.0, 2.0, 0.0], dtype=torch.float64) / np.sqrt(5)


def scene():
    t = tile()
    port = Port(
        surface((t.points - [0.5, 0.5, 0]) * 0.15, t.triangles),
        np.array([[2.0, -1.0, 0.0], [2.0, -1.0, 0.0]]),
    )
    plate = sheet([-0.16, 0.0, 0.03], 0.21, 2)
    block = cube([0.027, -0.001, 0.092], 0.061, 1)
    return port, dict(frequency_hz=HZ, sheets=(plate,), solid=block, order=8)


class Inputs(unittest.TestCase):
    def test_reject_before_assembly(self):
        port, settings = scene()
        run = DefaultSolver().solve_surfaces
        with (
            patch("antsolve.solvers.joint.metal.matrix", side_effect=AssertionError),
            patch("antsolve.solvers.joint.gradients.mutual", side_effect=AssertionError),
        ):
            for changes in (
                dict(frequency_hz=0),
                dict(frequency_hz=torch.tensor(1.0, requires_grad=True)),
                dict(epsilon_r=2 + 0.1j),
                dict(epsilon_r=float("nan")),
                dict(epsilon_r=None),
                dict(shifts=[(0, 0, 0)]),
                dict(shifts=[(0, 0, 0)] * 2 + [(0, 0, float("inf"))]),
                dict(order=0),
                dict(mutual_order=4),
                dict(limit_bytes=100),
                dict(incident=(N, P)),
                dict(voltage=0),
            ):
                with self.subTest(changes=changes), self.assertRaises(ValueError):
                    run(port, **(dict(settings, epsilon_r=2) | changes))
            with self.assertRaisesRegex(ValueError, "epsilon_r"):
                run(port, frequency_hz=HZ, epsilon_r=1)
            with self.assertRaisesRegex(ValueError, "projection"):
                run(Port(port.surface, np.zeros_like(port.drive)), frequency_hz=HZ)
            n = port.surface.n + settings["sheets"][0].n + 2 * settings["solid"].n
            with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
                DefaultSolver(max_matrix_bytes=16 * n * n - 1).solve_surfaces(
                    port, **settings, epsilon_r=2
                )

    def test_reject_colliding_mesh_before_coupling(self):
        port, settings = scene()
        with self.assertRaisesRegex(ValueError, "touch|intersect"):
            DefaultSolver().solve_surfaces(
                port,
                frequency_hz=HZ,
                solid=settings["solid"],
                epsilon_r=2,
                shifts=[(0, 0, 0), (0, 0, -0.092)],
            )
        # Only the last two bodies collide. Do not spend time computing
        # responses of the earlier pairs for this unusable configuration.
        with (
            patch("antsolve.solvers.joint.coupling.mutual", side_effect=AssertionError),
            patch("antsolve.solvers.joint.gradients.mutual", side_effect=AssertionError),
            self.assertRaisesRegex(ValueError, "touch|intersect"),
        ):
            DefaultSolver().solve_surfaces(
                port,
                **settings,
                epsilon_r=2,
                shifts=[(0, 0, 0), (0, 0, 0), (-0.187, 0, 0)],
            )

    def test_translation_inputs_remain_live(self):
        port, settings = scene()
        x = torch.zeros((), dtype=torch.float64, requires_grad=True)
        with self.assertRaisesRegex(ValueError, "fixed"):
            cube((x, 0.0, 0.0), 0.1, 1)
        with self.assertRaisesRegex(ValueError, "three|translations"):
            DefaultSolver().solve_surfaces(port, **settings, epsilon_r=2, shifts=[(0, 0)] * 3)


class Solve(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        port, settings = scene()
        cls.system = DefaultSolver().prepare_surfaces(port, **settings)
        cls.eps = 2 - 0.2j

    def test_voltage_scaling_energy_and_receive(self):
        tx = self.system.solve(epsilon_r=self.eps)
        drive = self.system.solve(epsilon_r=self.eps, voltage=-2j)
        self.assertEqual(
            self.system.unknowns,
            sum(c.surface.n for c in tx.currents) + tx.currents[-1].surface.n,
        )
        self.assertLess(tx.relative_residual, 1e-10)
        self.assertGreater(tx.current.real, 0)
        torch.testing.assert_close(tx.impedance, drive.impedance)
        torch.testing.assert_close(tx.accepted_power * 4, drive.accepted_power)
        f = tx.far_field(N[None, :])[0]
        torch.testing.assert_close(-2j * f, drive.far_field(N[None, :])[0])
        for pol in (P, Q):
            rx = self.system.solve(epsilon_r=self.eps, voltage=0, incident=(N, pol))
            with self.assertRaisesRegex(ValueError, "receiving"):
                _ = rx.impedance
            torch.testing.assert_close(
                (pol * f).sum(),
                -1j * tx.k * ETA / (4 * np.pi) * rx.current,
                rtol=1e-9,
                atol=1e-13,
            )
        outgoing = tx.radiated_power(order=9)
        heat = tx.absorbed_power(order=9)
        self.assertGreater(heat.item(), 0)
        self.assertLess(abs(((heat + outgoing) / tx.accepted_power - 1).item()), 1.0e-4)

    def test_remove_solid_preserves_metal_and_drops_one_shift(self):
        port, settings = scene()
        block = settings.pop("solid")
        fresh = DefaultSolver().solve_surfaces(port, **settings)
        bare = self.system.without_solid()
        self.assertEqual(self.system.unknowns - bare.unknowns, 2 * block.n)
        result = bare.solve()
        self.assertEqual(len(result.currents), 2)
        torch.testing.assert_close(result.impedance, fresh.impedance)
        torch.testing.assert_close(result.far_field(N[None]), fresh.far_field(N[None]))
        self.assertEqual(result.absorbed_power().item(), 0)
        with self.assertRaisesRegex(ValueError, "2 finite"):
            bare.solve(shifts=[(0, 0, 0)] * 3)
        self.assertEqual(len(self.system.solve(epsilon_r=self.eps).currents), 3)

    def test_reuse_at_zero_displacement_and_after_mutating_inputs(self):
        base = self.system.solve(epsilon_r=self.eps)
        # Reuse the geometry, including cached pairs, in two separate graphs.
        for _ in range(2):
            shifts = torch.zeros((3, 3), dtype=torch.float64, requires_grad=True)
            drive = torch.tensor(1 + 0j, dtype=torch.complex128)
            live = self.system.solve(epsilon_r=self.eps, shifts=shifts, voltage=drive)
            (slope,) = torch.autograd.grad(live.impedance.imag, shifts)
            self.assertGreater(abs(slope[2, 0].item()), 1e-4)
            torch.testing.assert_close(slope.sum(0), torch.zeros_like(slope[0]))
            with torch.no_grad():
                shifts[2, 0] += 0.02
                drive *= 2
                torch.testing.assert_close(live.impedance, base.impedance)
                torch.testing.assert_close(live.far_field(N[None]), base.far_field(N[None]))
        again = self.system.solve(epsilon_r=self.eps)
        self.assertFalse(again.current.requires_grad)
        torch.testing.assert_close(again.impedance, base.impedance)

    def test_receive_and_radiate_with_a_live_look_direction(self):
        angle = torch.tensor(0.4, dtype=torch.float64, requires_grad=True)
        direction = [angle.cos(), angle.sin(), 0]
        pol = [-angle.sin(), angle.cos(), 0]
        tx = self.system.solve(epsilon_r=self.eps)
        f = tx.far_field([direction])[0]
        observed = (f * torch.stack([*pol[:2], angle.new_zeros(())])).sum()
        rx = self.system.solve(epsilon_r=self.eps, voltage=0, incident=(direction, pol))
        expected = -1j * tx.k * ETA / (4 * np.pi) * rx.current
        torch.testing.assert_close(observed, expected)
        (left,) = torch.autograd.grad(observed.real, angle, retain_graph=True)
        (right,) = torch.autograd.grad(expected.real, angle)
        self.assertGreater(abs(right.item()), 1e-8)
        torch.testing.assert_close(left, right, rtol=1e-9, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "numeric type"):
            tx.far_field([(True, False, False)])
        with self.assertRaisesRegex(ValueError, "numeric type"):
            self.system.solve(epsilon_r=True)

    def test_real_objective_live_material_and_movement(self):
        def objective(x, y):
            soln = self.system.solve(epsilon_r=y - 0.2j, shifts=[(0, 0, 0), (0, 0, 0), (x, 0, 0)])
            field = soln.far_field(N[None, :])[0]
            return soln.impedance.imag + 2000 * (P * field).sum().abs()

        x = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        y = torch.tensor(2.0, dtype=torch.float64, requires_grad=True)
        g = torch.autograd.grad(objective(x, y), (x, y))
        for h in (1.0e-4, 5.0e-5):
            gx = (objective(h, 2) - objective(-h, 2)) / (2 * h)
            gy = (objective(0, 2 + h) - objective(0, 2 - h)) / (2 * h)
            torch.testing.assert_close(gx, g[0], rtol=5e-5, atol=1e-7)
            torch.testing.assert_close(gy, g[1], rtol=5e-5, atol=1e-7)

    def test_global_motion_is_a_phase(self):
        x = torch.tensor(0.04, dtype=torch.float64, requires_grad=True)
        base = self.system.solve(epsilon_r=self.eps)
        moved = self.system.solve(epsilon_r=self.eps, shifts=[(x, 0, 0)] * 3)
        torch.testing.assert_close(base.impedance, moved.impedance)
        f = moved.far_field(N[None, :])[0]
        expected = torch.exp(1j * base.k * N[0] * x) * base.far_field(N[None, :])[0]
        torch.testing.assert_close(f, expected, rtol=1e-9, atol=1e-13)
        (dx,) = torch.autograd.grad(f[2].real, x)
        torch.testing.assert_close(dx, -base.k * N[0] * expected[2].imag)

    def test_joint_jacobians_for_position_material_and_loss(self):
        def measures(x, order=None):
            epsilon = torch.complex(x[1], -x[2])
            shifts = [(0, 0, 0), (0, 0, 0), (0, x[0], 0)]
            solution = self.system.solve(epsilon_r=epsilon, shifts=shifts)
            p = (solution.far_field(N[None, :])[0] * P).sum()
            return torch.stack(
                (
                    solution.impedance.real,
                    solution.impedance.imag,
                    p.real,
                    p.imag,
                    solution.radiated_power(order=order),
                    1e6 * solution.absorbed_power(order=order),
                )
            )

        values = torch.tensor([0.0, 2.0, 0.2], dtype=torch.float64)
        reverse = torch.func.jacrev(measures)(values)
        forward = torch.func.jacfwd(measures)(values)
        torch.testing.assert_close(forward, reverse, rtol=1e-8, atol=1e-10)
        # Both the full scene and the solid fit the minimum automatic order.
        fixed = torch.func.jacrev(measures)(values, 16)
        torch.testing.assert_close(reverse[-2:], fixed[-2:], rtol=1e-8, atol=1e-10)
        for step in (1e-5, 5e-6):
            direction = values.new_tensor([0.1, -0.4, 1])
            centered = (
                measures(values + step * direction) - measures(values - step * direction)
            ) / (2 * step)
            torch.testing.assert_close(reverse @ direction, centered, rtol=3e-5, atol=1e-7)

    def test_receiving_flux_contains_the_exciting_wave(self):
        rx = self.system.solve(epsilon_r=self.eps, voltage=0, incident=(N, P))
        heat = rx.absorbed_power(order=10)
        self.assertGreater(heat.item(), 0.0)
        inward = rx.inward_flux((0.027, -0.001, 0.092), 0.052, order=16)
        torch.testing.assert_close(inward, heat, rtol=1e-3, atol=1e-12)

    def test_unrestricted_and_restricted_dipole(self):
        port = dipole((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21, around=4)
        options = dict(frequency_hz=HZ, order=7)
        m = DefaultSolver()
        full = m.solve_surfaces(port, **options)
        same = m.solve_surfaces(port, modes=(4, 2), **options)
        reduced = m.solve_surfaces(port, modes=(4, 0), **options)
        torch.testing.assert_close(same.impedance, full.impedance)
        self.assertEqual(reduced.currents[0].j.shape, full.currents[0].j.shape)
        self.assertGreater(reduced.current.real, 0)
        self.assertLess(abs((reduced.impedance / full.impedance - 1).item()), 1e-3)
        self.assertEqual(full.absorbed_power().item(), 0)
