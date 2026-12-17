"""Numerical observations on bound solutions, independent of the design searches."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np
import torch

from experiments.design import Point, Soil, Voltage, mesh_for, solve, wire
from experiments.design.antennas import dipole, doublet
from experiments.design.diagnostics import mesh_change, power_balance, surface_ring

HZ = 299_792_458.0
SOIL = Soil(13, 0.005)


def centered_doublet():
    # Same physical fixture as compatibility.validation.ladder.doublet(10, 14).
    a, b = Point(0, -0.05, 1), Point(0, 0.05, 1)
    wires = {
        "a": wire(a, Point(0, -0.05, 15), Point(-10, -0.05, 15), radius=0.001),
        "b": wire(b, Point(0, 0.05, 15), Point(10, 0.05, 15), radius=0.001),
    }
    return solve(wires, Voltage(a, b), frequency_hz=7.1e6, max_length_m=1)


class DiagnosticTests(unittest.TestCase):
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
        p = power_balance(s, orders=(2, 12))
        self.assertEqual(p.far_w.shape, (2,))
        self.assertAlmostEqual(p.far_w[0].item(), 5 * 0.00446109349185, delta=1e-12)
        self.assertGreater(abs(p.quadrature_change_w[0].item()), 0)
        torch.testing.assert_close(p.quadrature_change_w, p.far_w - p.coarse_far_w)
        self.assertFalse(p.far_w.requires_grad)
        self.assertTrue(s.accepted_power_w.requires_grad)
        for orders in ((0, 2), (2, 2), (3, 2), (True, 2), (2, 4.5)):
            with self.assertRaises(ValueError):
                power_balance(s, orders=orders)
        with self.assertRaisesRegex(ValueError, "scalar frequency"):
            surface_ring(s, wire="upper", leg=0, position_m=0.1)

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
            self.assertIs(plan, s._plan)
            normal = (points - [1.5, -0.05, 13]) / 0.001
            np.testing.assert_allclose(normal @ axis, 0, atol=1e-11)
            np.testing.assert_allclose(np.linalg.norm(normal, axis=-1), 1)
            around = np.cross(axis, normal)
            return 3j * axis + 4 * around, 2j * around

        with patch("experiments.design.diagnostics.fields", observe):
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

    def test_mesh_change_preserves_sweep_and_both_complex_fields(self):
        wires, source = doublet()
        options = dict(ground=SOIL, frequency_hz=[7.1e6, 14.2e6])
        first = solve(wires, source, max_length_m=1, **options)
        reordered = dict(reversed(wires.items()))
        mesh = mesh_for(reordered, source, max_length_m=0.75, drive_parts=2)
        last = solve(reordered, source, mesh=mesh, **options)
        angles = dict(azimuth_deg=[60, 90], elevation_deg=15)
        d = mesh_change(first, last, **angles)
        self.assertEqual(d.drive_parts, (1, 2))
        for name in ("impedance_ohm", "feed_current_a", "accepted_power_w"):
            expected = getattr(last, name) - getattr(first, name)
            torch.testing.assert_close(getattr(d, f"delta_{name}"), expected)
        et, ep = first.far_field(**angles)
        ft, fp = last.far_field(**angles)
        self.assertEqual(d.delta_r_e_phi_v.shape, (2, 2))
        torch.testing.assert_close(d.delta_r_e_theta_v, ft - et)
        torch.testing.assert_close(d.delta_r_e_phi_v, fp - ep)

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
            trial(layout=dict(wires, b=wire(b, Point(0.1, 0, 1.3), radius=0.001))),
        ):
            with self.assertRaisesRegex(ValueError, "same layout"):
                mesh_change(base, changed, azimuth_deg=0, elevation_deg=30)
