"""Air-side fields, work and derivatives of complete conducting antennas above ground."""

from math import pi
import unittest
from unittest.mock import patch

import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround, Soil
from antsolve.solvers.joint import box, round_dipole, sheet
from antsolve.solvers.joint import fields
from antsolve.solvers.joint.types import ETA


def antenna(z=0.55):
    return round_dipole((-0.15, 0, z), (0.15, 0, z), 0.002, 0.012, m=0, arm=5, parts=2)


HZ = 380e6
SOIL = Soil(13, 0.005)
SURFACE = PerfectGround()


class Inputs(unittest.TestCase):
    def test_geometry_and_material(self):
        solver = DefaultSolver()
        for ground in (True, object(), Soil(0.3, 0.1)):
            with self.subTest(ground=ground), self.assertRaises(ValueError):
                solver.prepare_surfaces(antenna(), frequency_hz=HZ, ground=ground)
        for order in (True, 8.0, 5, 25):
            with self.assertRaisesRegex(ValueError, "ground_order"):
                solver.prepare_surfaces(antenna(), frequency_hz=HZ, ground=SOIL, ground_order=order)
        assembly = solver.prepare_surfaces(
            antenna(), frequency_hz=HZ, ground=SOIL, solid=box((1, 1, 0.5), (1, 1, 1), (1, 1, 1))
        )
        with patch.object(assembly._reactions, "assemble", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "ground"):
                assembly.solve(epsilon_r=4)
        system = solver.prepare_surfaces(antenna(), frequency_hz=HZ, ground=SOIL)
        with patch.object(system._reactions, "assemble", side_effect=AssertionError):
            with self.assertRaises(ValueError):
                system.solve(shifts=((0, 0, -0.55),))
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            solver.prepare_surfaces(antenna(), frequency_hz=HZ, ground=SOIL, limit_bytes=4 * 2**20)

    def test_reject_before_illumination(self):
        system = DefaultSolver().prepare_surfaces(antenna(), frequency_hz=HZ, ground=SOIL)
        with patch.object(fields, "incident", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "ground"):
                system.solve(voltage=0, shifts=((0, 0, -1),), incident=((0, 0, 1), (0, 1, 0)))
            with self.assertRaisesRegex(ValueError, "grazing"):
                system.solve(voltage=0, incident=((1, 0, 0), (0, 1, 0)))
            with self.assertRaisesRegex(ValueError, "nonzero"):
                system.solve(voltage=0, incident=((0, 0, 1), (0, 0, 0)))


class WholeSystem(unittest.TestCase):
    def test_brewster_and_weak_contrast_reception(self):
        n = torch.tensor([2.0, 0.0, 1.0], dtype=torch.float64) / 5**0.5
        p = torch.tensor([1.0, 0.0, -2.0], dtype=torch.float64) / 5**0.5
        for eps, direction, pol in (
            (4, n, p),
            (4, n * (1 + 1e-11), p),
            (1 + 2**-52, (0.6, 0, 0.8), (0.8, 0, -0.6)),
        ):
            with self.subTest(eps=eps):
                rx = DefaultSolver().solve_surfaces(
                    antenna(),
                    frequency_hz=HZ,
                    ground=Soil(eps, 0),
                    voltage=0,
                    incident=(direction, pol),
                )
                self.assertGreater(abs(rx.current).item(), 0)

    def test_reflected_near_fields_use_relative_horizontal_phase(self):
        model = DefaultSolver().prepare_surfaces(antenna(), frequency_hz=HZ, ground=SURFACE)
        points = torch.tensor([[0.125, 0.0625, 0.25]], dtype=torch.float64)
        move = torch.tensor([2.0**40, -(2.0**40), 0.0], dtype=torch.float64)
        original = model.solve()
        shifted = model.solve(shifts=(move,))
        before = original.near_field(points)
        after = shifted.near_field(points + move)
        torch.testing.assert_close(after, before, rtol=1e-10, atol=1e-12)
        with patch.object(fields, "near", side_effect=AssertionError):
            with self.assertRaises(ValueError):
                original.near_field(points + move)

    def test_perfect_plane_image_both_fields_and_enclosing_flux(self):
        tx = DefaultSolver().solve_surfaces(antenna(), frequency_hz=HZ, ground=SURFACE, ground_order=12)
        image = DefaultSolver().solve_surfaces(
            (antenna(), antenna(-0.55)), frequency_hz=HZ, voltage=(1, -1)
        )
        torch.testing.assert_close(tx.current, image.current[0], rtol=5e-7, atol=1e-12)
        directions = [[0, 0, 1], [0, 1, 0], [0.6, 0, 0.8]]
        torch.testing.assert_close(
            tx.far_field(directions), image.far_field(directions), rtol=5e-7, atol=1e-9
        )
        points = torch.tensor([[0.05, 0.03, 0.17], [0.2, 0.08, 0.73]], dtype=torch.float64)
        # Image of the actual currents, independent of the reflected dyad.
        e, h = fields.near(tx.currents, tx.k, points)
        sign = torch.tensor([1.0, 1.0, -1.0], dtype=points.dtype)
        e1, h1 = fields.near(tx.currents, tx.k, sign * points)
        et, ht = tx.near_field(points)
        torch.testing.assert_close(et, e - sign * e1, rtol=2e-6, atol=1e-9)
        torch.testing.assert_close(ht, h + sign * h1, rtol=2e-6, atol=1e-11)
        powers = tx.power_split(order=10)
        self.assertEqual(powers.ground, 0)
        self.assertAlmostEqual((powers.total / tx.accepted_power).item(), 1, delta=3e-6)
        closed = tx.inward_flux((0, 0, 0.55), 0.30, order=12)
        self.assertAlmostEqual((-closed / tx.accepted_power).item(), 1, delta=2e-4)
        with self.assertRaises(ValueError):
            tx.far_field([[0, 0, -1]])
        with self.assertRaisesRegex(ValueError, "above"):
            tx.near_field([[0, 0, 0]])
        with self.assertRaisesRegex(ValueError, "above"):
            tx.inward_flux((0, 0, 0.5), 0.5)

    def test_real_earth_work_height_and_reception(self):
        system = DefaultSolver().prepare_surfaces(
            antenna(0.24),
            frequency_hz=HZ,
            ground=SOIL,
            passive_metals=(sheet((0.25, 0.04, 0.21), 0.14, 2),),
            conductivity=(58e6, None),
        )
        height = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)

        def at(h):
            return system.solve(shifts=((0, 0, h), (0, 0, h)))

        tx = at(height)
        (slope,) = torch.autograd.grad(tx.impedance.real, height)
        step = 2e-5
        numerical = (at(step).impedance - at(-step).impedance) / (2 * step)
        torch.testing.assert_close(slope, numerical.real, rtol=2e-5, atol=1e-6)
        with torch.no_grad():
            power = tx.power_split(order=10)
            for amount in (
                power.radiated,
                power.ground_propagating,
                power.ground_evanescent,
                tx.conductor_losses[0],
            ):
                self.assertGreater(amount, 0)
            self.assertEqual(tx.conductor_losses[1], 0)
            torch.testing.assert_close(power.radiated, tx.radiated_power(order=10))
            fraction = (power.total + tx.conductor_losses.sum()) / tx.accepted_power
            self.assertAlmostEqual(float(fraction), 1.0, delta=5e-6)
            self.assertGreater(
                abs(tx.impedance - system.without_passive_metals().solve().impedance), 1e-5
            )
            direction = (0, 0.6, 0.8)
            polarization = (1, 0, 0)
            rx = system.solve(voltage=0, incident=(direction, polarization))
            projected = tx.far_field([direction])[0, 0]
            torch.testing.assert_close(
                projected, -1j * tx.k * ETA / (4 * pi) * rx.current, atol=2e-10, rtol=1e-7
            )
            # An empty air volume cannot absorb either wave or scattered fields.
            self.assertLess(abs(rx.inward_flux((0, 0.3, 0.2), 0.07, order=5)), 2e-10)

    def test_multiple_ports_and_free_space(self):
        ports = (antenna(0.23), antenna(0.43))
        system = DefaultSolver().prepare_surfaces(ports, frequency_hz=HZ, ground=SOIL)
        y = system.admittance_matrix()
        torch.testing.assert_close(y, y.T)
        plus, minus = system.solve_drives(((1, 1), (1, -1)))
        torch.testing.assert_close(plus.current, y[:, 0] + y[:, 1])
        torch.testing.assert_close(minus.current, y[:, 0] - y[:, 1])
        free = DefaultSolver().solve_surfaces(ports[0], frequency_hz=HZ)
        split = free.power_split(order=8)
        self.assertEqual(split.ground, 0)
        torch.testing.assert_close(split.total, free.radiated_power(order=8))
