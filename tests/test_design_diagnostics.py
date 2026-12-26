"""Numerical observations on bound solutions, independent of the design searches."""

from dataclasses import fields, replace
import unittest
from unittest.mock import patch
import warnings

import numpy as np
import torch
from torch.autograd import forward_ad

from tests.fixtures.antennas import dipole, doublet
from antsolve.design import Point, Soil, Voltage, mesh_for, wire

# Reproduce the archived NEC-2 measurements, including signed power failures.
from antsolve.compat import solve
from antsolve.design.diagnostics import mesh_change, power_balance, surface_ring
from antsolve.kernels import Plan

HZ = 299_792_458.0
SOIL = Soil(13, 0.005)


def centered_doublet():
    # Same physical fixture as tests.fixtures.wires.doublet(10, 14).
    a, b = Point(0, -0.05, 1), Point(0, 0.05, 1)
    wires = {
        "a": wire(a, Point(0, -0.05, 15), Point(-10, -0.05, 15), radius=0.001),
        "b": wire(b, Point(0, 0.05, 15), Point(10, 0.05, 15), radius=0.001),
    }
    return solve(wires, Voltage(a, b), frequency_hz=7.1e6, max_length_m=1)


class DiagnosticTests(unittest.TestCase):
    def test_high_dipole_balance_includes_perfect_ground_image(self):
        from antsolve.design import PerfectGround, solve as solve_wire

        a, b = Point(-0.01, 0, 8), Point(0.01, 0, 8)
        wires = {
            "left": wire(Point(-0.25, 0, 8), a, radius=0.001),
            "right": wire(b, Point(0.25, 0, 8), radius=0.001),
        }
        s = solve_wire(wires, Voltage(a, b), frequency_hz=HZ, ground=PerfectGround())
        auto = power_balance(s)
        fixed = power_balance(s, orders=(24, 80))
        self.assertEqual(fixed.orders, (24, 80))
        self.assertGreater(auto.orders[1], 24)
        self.assertLess(auto.orders[0], auto.orders[1])
        torch.testing.assert_close(auto.far_w, fixed.far_w, rtol=1e-9, atol=0)
        torch.testing.assert_close(auto.far_w, s.accepted_power_w, rtol=1e-3, atol=0)

    def test_archived_balances_of_both_signs(self):
        # laws-power.csv. The horizontal doublet arms also need the phi polarization.
        for s, accepted, far in (
            (solve(*dipole(), frequency_hz=HZ), 0.00446465865473, 0.00446109349185),
            (centered_doublet(), 0.000108070291041, 0.00013273549339),
        ):
            p = power_balance(s)
            self.assertEqual(p.orders, (12, 24))
            self.assertAlmostEqual(p.accepted_w.item(), accepted, delta=1e-13)
            self.assertAlmostEqual(p.far_w.item(), far, delta=1e-13)
            self.assertAlmostEqual(p.residual_w.item(), far - accepted, delta=1e-13)

    def test_two_orders_on_one_frequency_sweep(self):
        length = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
        wires, v = dipole(length)
        s = solve(wires, replace(v, peak_v=1 + 2j), frequency_hz=[HZ, 290e6])
        # A narrow NumPy order still needs 128 distinct azimuths.
        p = power_balance(s, orders=(2, np.int8(64)))
        self.assertIs(type(p.orders[1]), int)
        self.assertEqual(p.far_w.shape, (2,))
        self.assertAlmostEqual(p.far_w[0].item(), 5 * 0.00446109349185, delta=1e-12)
        self.assertGreater(abs(p.quadrature_change_w[0].item()), 0)
        torch.testing.assert_close(p.quadrature_change_w, p.far_w - p.coarse_far_w)
        self.assertFalse(p.far_w.requires_grad)
        self.assertTrue(s.accepted_power_w.requires_grad)
        for orders in (2, (2,), (1, 2, 3), (0, 2), (2, 2), (3, 2), (True, 2), (2, 4.5)):
            with self.subTest(orders=orders), self.assertRaisesRegex(ValueError, "orders"):
                power_balance(s, orders=orders)
        with self.assertRaisesRegex(ValueError, "scalar frequency"):
            surface_ring(s, wire="upper", leg=0, position_m=0.1)

    def test_cpu_diagnostics_leave_the_design_graph_and_storage_alone(self):
        x = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
        with forward_ad.dual_level(), torch.device("meta"):
            # PyTorch uses its own deprecated JIT when initializing forward AD.
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                )
                length = forward_ad.make_dual(x, torch.ones_like(x))
            first = solve(*dipole(length), frequency_hz=length * (2 * HZ))
            last = solve(*dipole(), frequency_hz=HZ, max_length_m=0.015)
            accepted = first.accepted_power_w.item()
            with patch.object(Plan, "solve", side_effect=AssertionError("unexpected solve")):
                p = power_balance(first, orders=(1, 6))
                d = mesh_change(first, last, azimuth_deg=length, elevation_deg=-15)
                r = surface_ring(first, wire="upper", leg=0, position_m=0.1)
            self.assertTrue(np.isfinite(r.mean_outward_w_per_m2))
            for result in (p, d):
                for field in fields(result):
                    value = getattr(result, field.name)
                    if isinstance(value, torch.Tensor):
                        self.assertEqual(value.device.type, "cpu")
                        self.assertFalse(value.requires_grad)
                        self.assertIsNone(forward_ad.unpack_dual(value).tangent)
                        value.zero_()
            self.assertEqual(first.accepted_power_w.item(), accepted)
            self.assertEqual(first.frequency_hz.item(), HZ)
            self.assertEqual(length.item(), 0.5)
            self.assertIsNotNone(forward_ad.unpack_dual(first.impedance_ohm).tangent)
        (slope,) = torch.autograd.grad(first.impedance_ohm.real, x)
        self.assertTrue(torch.isfinite(slope) and slope != 0)

    def test_recutting_the_same_voltage_span(self):
        # The 0.50/21 m span stays fixed in all three runs in diagnostics.md.
        def trial(n, parts):
            layout = dipole()
            counts = {"lower": (n,), "upper": (n,)}
            mesh = mesh_for(*layout, counts=counts, drive_parts=parts)
            return solve(*layout, mesh=mesh, frequency_hz=HZ)

        first, split, intact = trial(10, 1), trial(20, 2), trial(20, 1)
        change = mesh_change(first, split, azimuth_deg=0, elevation_deg=0)
        self.assertEqual(change.drive_parts, (1, 2))
        for t in (change.frequency_hz, change.azimuth_deg, change.elevation_deg, change.delta_gain):
            self.assertEqual(t.shape, ())
        self.assertAlmostEqual(change.delta_impedance_ohm.item(), 0.2385 + 1.2418j, delta=5e-5)
        for solution, expected in ((split, -0.836), (intact, -248.760)):
            balance = power_balance(solution)
            self.assertAlmostEqual(balance.residual_w.item() * 1e6, expected, delta=0.0005)

    def test_same_physical_ring_after_recutting(self):
        # thin-wire.csv at z = 0.127 m. Keep the original voltage width.
        layout = dipole()
        for n, expected in ((10, 0.0423535764), (20, 0.00867612895)):
            mesh = mesh_for(*layout, counts={"lower": (n,), "upper": (n,)})
            s = solve(*layout, frequency_hz=HZ, mesh=mesh)
            ring = surface_ring(s, wire="upper", leg=0, position_m=0.127 - 0.5 / 42)
            self.assertEqual(ring.center_m, (0, 0, 0.127))
            self.assertAlmostEqual(ring.axial_rms_v_per_m, expected, delta=1e-8)
            self.assertLess(ring.circumferential_rms_v_per_m, 1e-10)
        feeder = surface_ring(centered_doublet(), wire="b", leg=0, position_m=7.21)
        self.assertAlmostEqual(feeder.circumferential_rms_v_per_m, 0.691371657, delta=1e-8)

    def test_signed_real_flux_on_a_tilted_leg(self):
        s = solve(*doublet(), ground=SOIL, frequency_hz=7.1e6)
        with self.assertRaisesRegex(ValueError, "free space"):
            power_balance(s)
        axis = np.array([-0.6, 0, 0.8])

        def observe(g, abc, points, *, plan):
            self.assertIs(plan, s._fields.plan)
            self.assertIs(g, s._fields.geometry)
            self.assertIs(abc, s._fields.abc)
            normal = (points - [1.5, -0.05, 13]) / 0.001
            np.testing.assert_allclose(normal @ axis, 0, atol=1e-11)
            np.testing.assert_allclose(np.linalg.norm(normal, axis=-1), 1)
            around = np.cross(axis, normal)
            return 3j * axis + 4 * around, 2j * around

        with patch("antsolve.design.solver.fields", observe):
            r = surface_ring(s, wire="line_a", leg=1, position_m=2.5, samples=17)
        self.assertAlmostEqual(r.axial_rms_v_per_m, 3)
        self.assertAlmostEqual(r.circumferential_rms_v_per_m, 4)
        self.assertAlmostEqual(r.mean_outward_w_per_m2, -3)

    def test_invalid_ring_sites(self):
        s = centered_doublet()
        for name, leg, distance in (
            (None, 0, 0.05),
            ("a", True, 1),
            ("a", -1, 1),
            ("a", 2, 1),
            ("a", 0, 0),
            ("a", 0, 0.001),
            ("b", 1, 0.001),
            ("b", 1, 10),
        ):
            with self.subTest(site=(name, leg, distance)), self.assertRaises(ValueError):
                surface_ring(s, wire=name, leg=leg, position_m=distance)
        s = solve(*dipole(), frequency_hz=HZ)
        for n in (True, 2, 4.5):
            with self.subTest(samples=n), self.assertRaisesRegex(ValueError, "samples"):
                surface_ring(s, wire="upper", leg=0, position_m=0.1, samples=n)
        # Exactly tangent to the 1 mm drive, even after adding the dipole offset.
        with self.assertRaisesRegex(ValueError, "clearance"):
            surface_ring(s, wire="upper", leg=0, position_m=0.002)
        surface_ring(s, wire="upper", leg=0, position_m=0.002001)

    def test_finite_fields_can_overflow_the_power_calculations(self):
        wires, source = dipole()
        s = solve(wires, replace(source, peak_v=1e155), frequency_hz=HZ)
        self.assertTrue(torch.isfinite(s.accepted_power_w))
        with self.assertRaisesRegex(ArithmeticError, "integrated"):
            power_balance(s)
        with self.assertRaises(ArithmeticError):
            surface_ring(s, wire="upper", leg=0, position_m=0.1)

    def test_entire_ring_must_clear_ground(self):
        a, b = Point(-0.01, 0, 0.0005), Point(0.01, 0, 0.0005)
        wires = {
            "a": wire(Point(-0.25, 0, 0.0005), a, radius=0.001),
            "b": wire(b, Point(0.25, 0, 0.0005), radius=0.001),
        }
        # Now caught for the whole conductor before any surface request.
        with self.assertRaisesRegex(ValueError, "clear the ground"):
            solve(wires, Voltage(a, b), frequency_hz=HZ, ground=SOIL)
        s = solve(*doublet(), ground=SOIL, frequency_hz=7.1e6)
        ring = surface_ring(s, wire="line_a", leg=1, position_m=2.5)
        self.assertTrue(np.isfinite(ring.mean_outward_w_per_m2))
        # On a vertical wire the whole ring can sit less than a radius above soil.
        a, b = Point(-0.01, 0, 0.24), Point(0.01, 0, 0.24)
        wires = {
            "a": wire(Point(-0.01, 0, 0.0002), a, radius=0.001),
            "b": wire(b, Point(0.01, 0, 0.0002), radius=0.001),
        }
        s = solve(wires, Voltage(a, b), frequency_hz=HZ, ground=SOIL)
        ring = surface_ring(s, wire="a", leg=0, position_m=0.0002)
        self.assertLess(ring.center_m[2], ring.radius_m)
        self.assertTrue(np.isfinite(ring.axial_rms_v_per_m))

    def test_mesh_change_preserves_sweep_and_both_complex_fields(self):
        wires, source = doublet()
        options = dict(ground=SOIL, frequency_hz=[7.1e6, 14.2e6])
        first = solve(wires, source, max_length_m=1, **options)
        wires, source = doublet()  # Rebuild every point, including the drive terminals.
        reordered = dict(reversed(wires.items()))
        mesh = mesh_for(reordered, source, max_length_m=0.75, drive_parts=2)
        last = solve(reordered, source, mesh=mesh, **options)
        az = torch.tensor([60, 90], dtype=torch.float64, requires_grad=True)
        el = torch.tensor([[0], [15]], dtype=torch.float64)
        angles = dict(azimuth_deg=az, elevation_deg=el)
        with (
            patch.object(Plan, "solve", side_effect=AssertionError("unexpected solve")),
            patch.object(first._fields.plan, "field", wraps=first._fields.plan.field) as a,
            patch.object(last._fields.plan, "field", wraps=last._fields.plan.field) as b,
        ):
            d = mesh_change(first, last, **angles)
        self.assertEqual((a.call_count, b.call_count), (1, 1))
        self.assertIs(d.before_mesh, first.mesh)
        self.assertIs(d.after_mesh, last.mesh)
        torch.testing.assert_close(d.frequency_hz, first.frequency_hz)
        self.assertFalse(d.azimuth_deg.requires_grad)
        self.assertFalse(d.delta_gain.requires_grad)
        torch.testing.assert_close(
            d.delta_gain, last.gain(**angles) - first.gain(**angles), rtol=0, atol=0
        )
        self.assertEqual(d.drive_parts, (1, 2))
        for name in ("impedance_ohm", "feed_current_a", "accepted_power_w"):
            expected = getattr(last, name) - getattr(first, name)
            torch.testing.assert_close(getattr(d, f"delta_{name}"), expected)
        et, ep = first.far_field(**angles)
        ft, fp = last.far_field(**angles)
        self.assertEqual(d.delta_r_e_phi_v.shape, (2, 2, 2))
        torch.testing.assert_close(d.delta_r_e_theta_v, ft - et)
        torch.testing.assert_close(d.delta_r_e_phi_v, fp - ep)
        with torch.no_grad():
            az.zero_()
            el.fill_(20)
        self.assertEqual(d.azimuth_deg.tolist(), [[60, 90], [60, 90]])
        self.assertEqual(d.elevation_deg.tolist(), [[0, 0], [15, 15]])
        with self.assertRaisesRegex(ValueError, "elevation"):
            mesh_change(first, last, azimuth_deg=0, elevation_deg=-1)

    def test_nonpositive_power_only_prevents_gain_comparison(self):
        # The signed-power control is negative only at 300 MHz for n = 9.
        a, b = Point(0.22, 0, 0), Point(0.28, 0, 0)
        wires = {
            "lower": wire(Point(0, 0, 0), a, radius=0.001),
            "upper": wire(b, Point(0.5, 0, 0), radius=0.001),
            "passive": wire(Point(0, 0.003, 0), Point(0.5, 0.003, 0), radius=0.001),
        }
        drive = Voltage(a, b)

        def trial(n):
            counts = {"lower": (7,), "upper": (7,), "passive": (n,)}
            mesh = mesh_for(wires, drive, counts=counts)
            return solve(wires, drive, mesh=mesh, frequency_hz=[200e6, 300e6])

        a, b = trial(9), trial(15)
        self.assertEqual((a.accepted_power_w > 0).tolist(), [True, False])
        self.assertTrue((b.accepted_power_w > 0).all())
        for first, last in ((a, b), (b, a)):
            d = mesh_change(first, last, azimuth_deg=10, elevation_deg=[0, 20])
            self.assertIsNone(d.delta_gain)
            torch.testing.assert_close(
                d.delta_accepted_power_w, last.accepted_power_w - first.accepted_power_w
            )
            torch.testing.assert_close(
                d.delta_impedance_ohm, last.impedance_ohm - first.impedance_ohm
            )
            self.assertTrue(torch.isfinite(d.delta_r_e_theta_v).all())
            self.assertTrue(torch.isfinite(d.delta_r_e_phi_v).all())

    def test_comparison_rejects_changed_antenna_drive_or_environment(self):
        a, b = Point(0, 0, 1), Point(0.1, 0, 1)
        c, d = Point(0, 0, 1.2), Point(0.1, 0, 1.2)
        wires = {"a": wire(a, c, radius=0.001), "b": wire(b, d, radius=0.001)}

        def trial(v=Voltage(a, b), hz=HZ, ground=SOIL, layout=wires):
            return solve(layout, v, frequency_hz=hz, ground=ground, max_length_m=0.05)

        base = trial()
        for changed in (
            trial(Voltage(a, d)),
            trial(Voltage(b, a)),
            trial(Voltage(a, b, peak_v=1j)),
            trial(Voltage(a, b, radius=0.002)),
            trial(hz=HZ + 1),
            trial(hz=[HZ]),
            trial(ground=None),
            trial(ground=Soil(14, 0.005)),
            trial(layout={"renamed": wires["a"], "b": wires["b"]}),
            trial(layout=dict(wires, b=wire(d, b, radius=0.001))),
            trial(Voltage(a, b, radius=0.001), layout=dict(wires, b=wire(b, d, radius=0.002))),
            trial(layout=dict(wires, b=wire(b, Point(0.1, 0, 1.3), radius=0.001))),
        ):
            with self.assertRaisesRegex(ValueError, "same layout"):
                mesh_change(base, changed, azimuth_deg=0, elevation_deg=30)
