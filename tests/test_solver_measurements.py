"""Check the same physical diagnostics on bound responses from either wire solver."""

import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import torch

from antsolve import NEC2, Galerkin
from antsolve.design import Solution, mesh_for, solve
from antsolve.design.diagnostics import mesh_change, power_balance, surface_ring
from antsolve.design.physical import SeriesLoad
from antsolve.kernels import Plan
from antsolve.solvers.problem import Sampling, Wires
from tests.fixtures.antennas import F0, _doublet, dipole, yagi
from tests.fixtures import wires
from tests.reference import flux
from tests.reference.wire.control import LineControl

LOOK = dict(azimuth_deg=[0, 60], elevation_deg=[[10], [30]])


def _ring_reference(geometry, currents, center, axis):
    """Direct dyadic E and curl H integration on the metal at known coordinates."""
    n = 16
    angle = np.arange(n)[:, None] * (2 * np.pi / n)
    u = np.array([0, 1, 0])
    normal = np.cos(angle) * u + np.sin(angle) * np.cross(axis, u)
    points = center + 0.001 * normal
    e, h = flux.project(geometry, currents, points, order=18)
    around = np.cross(axis, normal)
    for i in range(len(currents)):
        axial = e[:, i] @ axis
        azimuthal = (e[:, i] * around).sum(-1)
        # Compute radial flow in the local cylindrical basis.
        hz = h[:, i] @ axis
        hp = (h[:, i] * around).sum(-1)
        outward = 0.5 * (azimuthal * hz.conj() - axial * hp.conj()).real
        yield (
            np.linalg.norm(axial) / np.sqrt(n),
            np.linalg.norm(azimuthal) / np.sqrt(n),
            outward.mean(),
        )


class SharedMeasurements(unittest.TestCase):
    def test_doublet_sphere_and_local_flux_at_the_bend(self):
        # The independent fixture has the same cuts as the two physical paths.
        plan = Plan(wires.doublet(5, 7, spacing=0.05))
        g = plan.geometry()

        sampling = Sampling.from_counts(tuple(w.n for w in plan.m.wires), 1)
        currents = [(g, plan.solve(g)[-1])]
        for method in (LineControl(), Galerkin()):
            system = method.prepare(Wires.from_model(plan.m), sampling, 7.1e6)
            response = system.excite((sampling.voltage_on_segment(plan.n, 1),))
            currents.append((response._geometry, response._abc))
        stations = [
            solver.solve(*_doublet(), frequency_hz=7.1e6, max_length_m=2.0)
            for solver in (NEC2(), LineControl(), Galerkin())
        ]
        for station, ratio in zip(stations, [1.62066916, 1.000000005, 1.0], strict=True):
            p = power_balance(station)
            for far in (p.coarse_far_w, p.far_w):
                self.assertAlmostEqual((far / p.accepted_w).item(), ratio, delta=1e-7)
        # A near-perfect global balance can coexist with large, opposing
        # apparent power flows on the two passive conductors at a bend.
        for wire, position, center, axis in (
            ("line_b", 13.59, [0, 0.025, 14.59], [0, 0, 1]),
            ("right", 0.412, [0.412, 0.025, 15], [1, 0, 0]),
        ):
            expected = [next(_ring_reference(geo, [abc], center, axis)) for geo, abc in currents]
            for station, reference in zip(stations, expected, strict=True):
                r = surface_ring(station, wire=wire, leg=0, position_m=position, samples=16)
                np.testing.assert_allclose(r.center_m, center, rtol=0, atol=1e-14)
                self.assertEqual(r.radius_m, 0.001)
                observed = (
                    r.axial_rms_v_per_m,
                    r.circumferential_rms_v_per_m,
                    r.mean_outward_w_per_m2,
                )
                # The exterior integral uses its own quadrature and fields.
                np.testing.assert_allclose(observed, reference, rtol=1e-4, atol=1e-12)
                if station is stations[1]:
                    sign = -1 if wire == "line_b" else 1
                    self.assertGreater(sign * r.mean_outward_w_per_m2, 0.001)
                if station is stations[2]:
                    self.assertLess(abs(r.mean_outward_w_per_m2), 0.001)

    def test_normalization_belongs_to_the_bound_solution(self):
        # This analytical field has no NEC plan or expansion. Give its
        # projector deliberately different angle and impedance constants.
        def pair(theta, phi):
            return theta.cos().to(torch.complex128), 1j * phi.sin()

        spot = solve(*dipole(), frequency_hz=F0)
        scale = replace(spot._profile, eta=150.0, radians_per_degree=0.02)
        provider = SimpleNamespace(far_field=pair, batch_size=5)
        sample = replace(spot, _fields=provider, _profile=scale, _solver="analytic")
        # Full-sphere averages of cos²(theta) and sin²(phi) are 1/3 and 1/2.
        exact = 4 * np.pi * (1 / 3 + 1 / 2) / (2 * scale.eta)
        balance = power_balance(sample, orders=(3, 5))
        self.assertAlmostEqual(balance.coarse_far_w.item(), exact, places=14)
        self.assertAlmostEqual(balance.far_w.item(), exact, places=14)
        expected = (np.cos(1.1) ** 2 + np.sin(1.8) ** 2) * scale.two_pi / scale.eta
        gain = sample.gain(azimuth_deg=90, elevation_deg=35)
        self.assertAlmostEqual((gain * sample.accepted_power_w).item(), expected, places=14)
        series = SeriesLoad(sample.source.minus, sample.source.plus, resistance_ohm=12)
        loaded = replace(sample, _loads=(series,))
        with self.assertRaisesRegex(ValueError, "missing its dissipated power"):
            power_balance(loaded)
        with self.assertRaisesRegex(ValueError, "same layout"):
            mesh_change(sample, loaded, **LOOK)

    def test_mesh_change_tracks_actual_drive_resolution_and_solver(self):
        args = yagi()
        mesh = mesh_for(*args, max_length_m=0.08, drive_parts=3)
        parts = (1,) * (mesh.segment_count - 3) + (1, 3, 2)
        options = dict(mesh=mesh, frequency_hz=[F0, 302e6])
        baseline = solve(*args, **options)
        self.assertEqual(baseline.solver, "default")
        self.assertEqual(baseline.subdivisions, 1)
        for solver in (NEC2(), Galerkin()):
            first = solver.solve(*args, **options)
            last = solver.solve(*args, **options, subdivisions=parts)
            for station in (first, last):
                self.assertIs(type(station), Solution)
                self.assertFalse(station.has_loads)
                with self.assertRaises(TypeError):
                    replace(station, solver="other")
                with self.assertRaises(TypeError):
                    replace(station, subdivisions=2)
            if first.solver != baseline.solver:
                with self.assertRaisesRegex(ValueError, "same solver"):
                    mesh_change(baseline, first, **LOOK)
            else:
                equal = mesh_change(baseline, first, **LOOK)
                self.assertEqual(equal.delta_impedance_ohm.abs().sum().item(), 0)
            d = mesh_change(first, last, **LOOK)
            self.assertEqual(d.solver, solver.name)
            self.assertIs(d.before_mesh, mesh)
            self.assertIs(d.after_mesh, mesh)
            self.assertEqual((d.before_subdivisions, d.after_subdivisions), (1, parts))
            self.assertEqual(d.drive_parts, (3, 6))
            self.assertEqual(d.delta_gain.shape, (2, 2, 2))
            torch.testing.assert_close(d.delta_gain, last.gain(**LOOK) - first.gain(**LOOK))
            for key in ("feed_current_a", "impedance_ohm", "accepted_power_w"):
                torch.testing.assert_close(
                    getattr(d, "delta_" + key), getattr(last, key) - getattr(first, key)
                )

    def test_refinement_resamples_the_same_physical_ring(self):
        args = dipole()
        mesh = mesh_for(*args, max_length_m=0.04)
        fine = mesh.subdivide(wire_factor=2, drive_factor=2)
        site = dict(wire="upper", leg=0, position_m=0.123)
        for solver in (NEC2(), Galerkin()):
            s = solver.solve(*args, mesh=mesh, subdivisions=2, frequency_hz=F0)
            same = solver.solve(*args, mesh=fine, frequency_hz=F0)
            self.assertEqual(s.segment_currents_a.numel(), mesh.segment_count)
            self.assertEqual(same.segment_currents_a.numel(), fine.segment_count)
            a, b = surface_ring(s, **site), surface_ring(same, **site)
            self.assertEqual(a.center_m, b.center_m)
            self.assertAlmostEqual(a.axial_rms_v_per_m, b.axial_rms_v_per_m, delta=1e-9)
            self.assertAlmostEqual(a.mean_outward_w_per_m2, b.mean_outward_w_per_m2, delta=1e-9)
            for first, last in ((s, same), (same, s)):
                d = mesh_change(first, last, **LOOK)
                self.assertEqual(d.drive_parts, (2, 2))
                self.assertLess(d.delta_impedance_ohm.abs().item(), 1e-8)

    def test_diagnostics_reuse_each_solution_and_leave_fixed_mesh_gradients_live(self):
        mesh = mesh_for(*yagi(), max_length_m=0.08)
        x = torch.tensor(0.2, dtype=torch.float64, requires_grad=True)
        for solver in (NEC2(), Galerkin()):

            def station(distance, parts=1):
                return solver.solve(
                    *yagi(spacing=distance), mesh=mesh, frequency_hz=F0, subdivisions=parts
                )

            def objective(s):
                return s.gain(**LOOK).mean() + 0.001 * s.impedance_ohm.imag

            with torch.inference_mode():
                comparison = station(x, 2)
            current = station(x)
            with (
                patch.object(Plan, "solve", side_effect=AssertionError("unexpected solve")),
                patch.object(
                    type(solver), "prepare", side_effect=AssertionError("unexpected preparation")
                ),
            ):
                p = power_balance(current)
                d = mesh_change(current, comparison, **LOOK)
                ring = surface_ring(current, wire="director", leg=0, position_m=0.12)
                self.assertTrue(np.isfinite(ring.axial_rms_v_per_m))
                self.assertFalse(p.far_w.requires_grad or d.delta_gain.requires_grad)
                (slope,) = torch.autograd.grad(objective(current), x)
            h = 1e-5
            with torch.no_grad():
                fd = (objective(station(x + h)) - objective(station(x - h))) / (2 * h)
            torch.testing.assert_close(slope, fd, rtol=2e-5, atol=1e-7)
            self.assertGreater(abs(slope.item()), 0.1)

    def test_field_shape_and_frequency_guards_prevent_accidental_broadcast(self):
        for solver in (NEC2(), Galerkin()):
            spot = solver.solve(*dipole(), frequency_hz=F0)
            sweep = solver.solve(*dipole(), frequency_hz=[F0])
            self.assertEqual(power_balance(spot).far_w.shape, ())
            self.assertEqual(power_balance(sweep).far_w.shape, (1,))
            with self.assertRaisesRegex(ValueError, "scalar frequency"):
                surface_ring(sweep, wire="upper", leg=0, position_m=0.12)
            with self.assertRaisesRegex(ValueError, "same layout"):
                mesh_change(spot, sweep, **LOOK)
            missing_axis = (torch.ones(4, dtype=torch.complex128),) * 2
            with patch.object(type(sweep._fields), "far_field", return_value=missing_axis):
                with self.assertRaisesRegex(ValueError, "per frequency"):
                    sweep.gain(**LOOK)
            single = (np.ones((1, 3), dtype=np.complex128),) * 2
            with patch.object(type(spot._fields), "near_fields", return_value=single):
                with self.assertRaisesRegex(ValueError, "per observation"):
                    surface_ring(spot, wire="upper", leg=0, position_m=0.12)
