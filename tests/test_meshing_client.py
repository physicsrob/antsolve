"""Use the mesh selector as a caller, entirely through public functions."""

import unittest
import warnings

import torch

from tests.fixtures.antennas import dipole, yagi
from antsolve.design.selection import StabilityWarning, optimize_mesh
from antsolve import compat
from antsolve.design import MeshContactError, Point, Voltage, mesh_for, solve, wire
from antsolve.design.diagnostics import mesh_change

HZ = (282e6, 305e6)
LOOKS = ((0, 0), (65, 35))


class MeshClientTests(unittest.TestCase):
    def setUp(self):
        self.layout = dipole(0.489)
        self.seed = mesh_for(*self.layout, max_length_m=0.04)

    def test_default_stability_on_the_initial_cuts(self):
        # The historical cases below use the same three inputs. The
        # default can finish the first complete comparison in each case.
        for layout, step, frequencies, looks, expected in [
            (dipole(), 0.030, 299_792_458, [(0, 0)], 0.00016128),
            (yagi(spacing=0.212), 0.06, HZ, LOOKS, 0.00213385),
            (self.layout, 0.04, HZ, LOOKS, 0.00021571),
        ]:
            seed = mesh_for(*layout, max_length_m=step)
            with self.subTest(segments=seed.segment_count):
                study = optimize_mesh(
                    *layout,
                    mesh=seed,
                    frequency_hz=frequencies,
                    directions=looks,
                    stability=0.005,
                    max_solves=4,
                )
                self.assertTrue(study.met)
                self.assertEqual(study.solution.solver, "default")
                self.assertEqual(len(study.trials), 4)
                self.assertIs(study.mesh, seed)
                self.assertAlmostEqual(study.selected.worst, expected, places=7)

    def test_dipole_pass_is_local_to_the_tested_counts(self):
        layout = dipole()
        seed = mesh_for(*layout, max_length_m=0.030)
        study = optimize_mesh(
            *layout,
            mesh=seed,
            frequency_hz=299_792_458,
            solve=compat.solve,
            directions=[(0, 0)],
            stability=0.02,
            growth="increment",
            max_solves=13,
        )
        self.assertTrue(study.met)
        self.assertEqual(study.mesh, seed.subdivide(wire_factor=3, drive_factor=3))
        first = study.solution

        def impedance_change(n):
            counts = {"lower": (n,), "upper": (n,)}
            cuts = mesh_for(*layout, counts=counts, drive_parts=study.mesh.drive_parts)
            other = compat.solve(*layout, mesh=cuts, frequency_hz=first.frequency_hz)
            change = mesh_change(first, other, azimuth_deg=0, elevation_deg=0)
            scale = max(first.impedance_ohm.abs(), other.impedance_ohm.abs())
            return (change.delta_impedance_ohm.abs() / scale).item()

        # The study went from 24 to 32 per arm. A different uniform count
        # on the same arms exceeds the request, even with the drive unchanged.
        self.assertAlmostEqual(impedance_change(32), study.selected.worst)
        self.assertAlmostEqual(study.selected.worst, 0.01817, places=5)
        self.assertAlmostEqual(impedance_change(37), 0.02618, places=5)

    def test_joint_request_can_leave_just_gain_unresolved(self):
        layout = yagi(spacing=0.212)
        seed = mesh_for(*layout, max_length_m=0.06)
        with self.assertWarns(StabilityWarning):
            study = optimize_mesh(
                *layout,
                mesh=seed,
                frequency_hz=HZ,
                directions=LOOKS,
                stability=0.15,
                max_solves=4,
                solve=compat.solve,
            )
        self.assertEqual(study.unresolved, ("gain",))
        self.assertLess(study.selected.impedance.fraction, study.stability)
        limit = study.selected.gain
        self.assertGreater(limit.fraction, study.stability)
        self.assertEqual((limit.hz, limit.direction), (HZ[1], LOOKS[1]))
        az, el = zip(*LOOKS)
        gains = study.solution.gain(azimuth_deg=az, elevation_deg=el)
        for row, sample in zip(gains, study.selected.candidate.samples, strict=True):
            torch.testing.assert_close(row, row.new_tensor(sample.gain))
        (trial,) = (t for t in study.trials if (t.factor, t.parts) == (limit.factor, limit.parts))
        a, b = gains[1, 1].item(), trial.samples[1].gain[1]
        self.assertAlmostEqual(limit.fraction, abs(a - b) / max(a, b))

    def test_retry_stops_after_first_complete_passing_comparison(self):
        args = dict(
            mesh=self.seed,
            frequency_hz=HZ,
            stability=0.05,
            directions=LOOKS,
            growth="increment",
            solve=compat.solve,
        )
        with self.assertWarns(StabilityWarning):
            short = optimize_mesh(*self.layout, max_solves=4, **args)
        self.assertEqual(short.stop, "max_solves")
        self.assertFalse(short.met)
        self.assertIs(short.mesh, self.seed)
        study = optimize_mesh(*self.layout, max_solves=13, **args)
        self.assertTrue(study.met)
        self.assertEqual(study.stop, "target")
        self.assertEqual(len(short.trials), 4)
        self.assertAlmostEqual(study.checks[0].worst, short.selected.worst)
        self.assertEqual(len(study.trials), 7)
        self.assertEqual(len({(t.factor, t.parts) for t in study.trials}), 7)
        self.assertEqual(study.mesh.counts, {"lower": (12,), "upper": (12,)})
        self.assertEqual(study.mesh.drive_parts, 2)
        self.assertEqual(study.selected.candidate, study.trials[3])

    def test_too_few_segments_for_any_complete_comparison(self):
        with self.assertWarns(StabilityWarning):
            study = optimize_mesh(
                *self.layout,
                mesh=self.seed,
                frequency_hz=HZ,
                directions=LOOKS,
                stability=0.1,
                max_segments=2 * len(self.seed.segments) - 1,
            )
        self.assertEqual(study.stop, "max_segments")
        self.assertEqual(study.unresolved, ("impedance", "gain"))
        self.assertIsNone(study.selected.worst)
        self.assertIs(study.mesh, self.seed)
        self.assertEqual(len(study.trials), 1)

    def test_doubling_respects_the_total_size_and_initial_drive_parts(self):
        seed = mesh_for(*self.layout, max_length_m=0.04, drive_parts=2)
        budget = 8 * len(seed.segments) - 1
        with self.assertWarns(StabilityWarning):
            study = optimize_mesh(
                *self.layout, mesh=seed, frequency_hz=HZ, stability=1e-9, max_segments=budget
            )
        self.assertEqual(study.stop, "max_segments")
        self.assertEqual(
            [(t.factor, t.parts) for t in study.trials],
            [(1, 2), (2, 2), (1, 4), (2, 4), (4, 4), (2, 8), (4, 8)],
        )
        self.assertTrue(all(t.segments <= budget for t in study.trials))
        self.assertEqual(study.mesh.drive_parts, study.selected.candidate.parts)
        with self.assertRaisesRegex(ValueError, "growth"):
            optimize_mesh(
                *self.layout, mesh=seed, frequency_hz=HZ, stability=0.01, growth="unknown"
            )

    def test_seed_must_fit_budget(self):
        with self.assertRaisesRegex(ValueError, "max_segments"):
            optimize_mesh(
                *self.layout,
                mesh=self.seed,
                frequency_hz=HZ,
                stability=0.05,
                max_segments=len(self.seed.segments) - 1,
            )

    def test_mesh_dependent_node_contact_invalidates_only_affected_probes(self):
        # A tip is 0.4 mm from the left wire's midpoint. Two segments put
        # a node there with 0.5 mm tolerance. Four reduce that to 0.25 mm.
        a, b = Point(1, 0, 0), Point(1.2, 0, 0)
        wires = {
            "left": wire(Point(0, 0, 0), a, radius=1e-5),
            "right": wire(b, Point(2, 0, 0), radius=1e-5),
            "tip": wire(Point(0.5, 0.0004, 0), Point(0.5, 0.1, 0), radius=1e-5),
        }
        source = Voltage(a, b)
        seed = mesh_for(wires, source, max_length_m=1.0)
        rejected = mesh_for(wires, source, counts={name: (2,) for name in wires})
        with self.assertRaisesRegex(MeshContactError, "new wire contact") as exc:
            solve(wires, source, mesh=rejected, frequency_hz=7.1e6)
        self.assertIsInstance(exc.exception, ValueError)

        kwargs = dict(mesh=seed, frequency_hz=7.1e6, stability=0.05)
        with self.assertWarnsRegex(StabilityWarning, "no complete comparison"):
            short = optimize_mesh(wires, source, max_solves=4, **kwargs)
        self.assertIs(short.mesh, seed)
        self.assertEqual(short.unresolved, ("impedance",))
        self.assertIsNone(short.checks[0].worst)
        self.assertEqual(
            [t.error for t in short.trials], [None, str(exc.exception), None, str(exc.exception)]
        )

        study = optimize_mesh(wires, source, max_solves=10, **kwargs)
        self.assertTrue(study.met)
        self.assertEqual(study.selected.candidate.factor, 4)
        self.assertEqual(study.trials[:4], short.trials)
        self.assertIsNone(study.checks[1].worst)

        # Actual intersection is an invalid layout, independent of the cuts.
        wires["tip"] = wire(Point(0.5, 0, 0), Point(0.5, 0.1, 0), radius=1e-5)
        with self.assertRaisesRegex(ValueError, "unintended contact"):
            optimize_mesh(wires, source, **kwargs)

    def test_differentiate_new_geometry_with_returned_cuts(self):
        x = torch.tensor(0.489, dtype=torch.float64, requires_grad=True)
        study = optimize_mesh(*dipole(x), mesh=self.seed, frequency_hz=HZ[0], stability=0.1)
        self.assertTrue(study.met)
        self.assertIsNone(study.selected.gain)
        self.assertFalse(study.solution.impedance_ohm.requires_grad)

        def resistance(length):
            return solve(*dipole(length), mesh=study.mesh, frequency_hz=HZ[0]).impedance_ohm.real

        y = torch.tensor(0.48, dtype=torch.float64, requires_grad=True)
        (slope,) = torch.autograd.grad(resistance(y), y)
        h = 1e-6
        fd = (resistance(y.item() + h) - resistance(y.item() - h)) / (2 * h)
        self.assertGreater(abs(slope.item()), 1)
        torch.testing.assert_close(slope, fd, rtol=1e-5, atol=1e-6)

    def test_mesh_search_excludes_forward_mode_and_preserves_small_targets(self):
        forward = torch.autograd.forward_ad
        x = torch.tensor(0.489, dtype=torch.float64)
        with forward.dual_level():
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                )
                length = forward.make_dual(x, torch.ones_like(x))
            with self.assertWarnsRegex(StabilityWarning, "0.0001%"):
                study = optimize_mesh(
                    *dipole(length),
                    mesh=self.seed,
                    frequency_hz=HZ[0],
                    stability=1e-6,
                    max_solves=4,
                )
            self.assertIsNone(forward.unpack_dual(study.solution.impedance_ohm).tangent)
            fresh = solve(*dipole(length), mesh=study.mesh, frequency_hz=HZ[0])
            self.assertIsNotNone(forward.unpack_dual(fresh.impedance_ohm).tangent)
