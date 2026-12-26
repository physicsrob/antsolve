"""The installed wire interface and its agreement with the historical entry point."""

from pathlib import Path
import re
from typing import get_type_hints
import unittest
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from antsolve import design
from antsolve.design import Point, Soil, Voltage, mesh_for, solve, wire
from antsolve.design.diagnostics import mesh_change

from tests.fixtures import model


class DesignAPITests(unittest.TestCase):
    def test_standalone_public_guide(self):
        path = Path(__file__).resolve().parents[1] / "docs" / "design.md"
        blocks = re.findall(r"```python\n(.*?)```", path.read_text(encoding="utf-8"), flags=re.DOTALL)
        self.assertGreaterEqual(len(blocks), 4)
        # One marked example needs the optional compiler. The installed check in
        # tests/joint/check_installed.py runs it. Every other block runs here.
        (surface,) = (block for block in blocks if "C++17" in block)
        self.assertIn("round_orders", surface)
        namespace = {}
        with patch("builtins.print"):
            for block in blocks:
                if block is not surface:
                    exec(compile(block, str(path), "exec"), namespace)
        station = namespace["station"]
        self.assertEqual(namespace["gain"].shape, (3, 2, 91))
        self.assertEqual(namespace["i"][0, 1].item(), 39)
        self.assertAlmostEqual(station.impedance_ohm[0].item(), 409.83 - 1143.80j, delta=0.01)
        self.assertAlmostEqual(namespace["gradient"][0].item(), 0.173, delta=0.001)
        change = namespace["change"]
        self.assertEqual(
            (change.before_mesh.segment_count, change.after_mesh.segment_count), (49, 97)
        )
        self.assertEqual(change.drive_parts, (1, 1))
        self.assertEqual(change.frequency_hz.item(), 7.1e6)
        self.assertTrue(torch.isfinite(change.delta_gain))
        balance = namespace["balance"]
        self.assertTrue((balance.residual_w.abs() / balance.accepted_w < 1e-6).all())
        self.assertEqual(namespace["ring"].center_m, (1.5, -0.05, 13.0))

    def test_one_coordinate_read_per_joint_in_both_mesh_paths(self):
        reads = []

        class MeasuredPoint(Point):
            def xyz(self):
                reads.append(self)
                return super().xyz()

        tip, joint, a, b, end = [MeasuredPoint(0, 0, z) for z in (-0.25, -0.1, -0.01, 0.01, 0.25)]
        wires = {
            "tip": wire(tip, joint, radius=0.001),
            "base": wire(joint, a, radius=0.001),
            "upper": wire(b, end, radius=0.001),
        }
        source = Voltage(a, b)
        seed = solve(wires, source, frequency_hz=300e6)
        self.assertEqual(reads, [tip, joint, a, b, end])
        reads.clear()
        fixed = solve(dict(reversed(wires.items())), source, mesh=seed.mesh, frequency_hz=300e6)
        self.assertEqual(reads, [tip, joint, a, b, end])
        self.assertIs(fixed.wires["tip"].points[1], fixed.wires["base"].points[0])
        torch.testing.assert_close(fixed.impedance_ohm, seed.impedance_ohm)

    def test_sampling_grids_preserve_real_values_and_reject_masked_entries(self):
        a, b = Point(0, 0, -0.01), Point(0, 0, 0.01)
        wires = {
            "lower": wire(Point(0, 0, -0.25), a, radius=0.001),
            "upper": wire(b, Point(0, 0, 0.25), radius=0.001),
        }
        drive = Voltage(a, b)
        hz = np.array([299792458, 300000000], dtype=">f8")[::-1]
        with self.assertRaisesRegex(ValueError, "frequency_hz.*masked"):
            solve(wires, drive, frequency_hz=np.ma.array(hz, mask=[False, True]))
        s = solve(wires, drive, frequency_hz=np.ma.array(hz))
        np.testing.assert_array_equal(s.frequency_hz.numpy(), hz)
        with self.assertRaisesRegex(ValueError, "elevation_deg.*masked"):
            s.gain(azimuth_deg=90, elevation_deg=np.ma.array([0, 15], mask=[True, False]))

    def test_public_names_and_types(self):
        names = {
            "Mesh",
            "MeshContactError",
            "Point",
            "Soil",
            "Solution",
            "Voltage",
            "Wire",
            "mesh_for",
            "solve",
            "wire",
        }
        self.assertFalse(names.difference(design.__all__))
        self.assertIsNot(design.Wire, antsolve.Wire)
        self.assertIsNot(design.Solution, antsolve.Solution)
        for name in design.__all__:
            get_type_hints(getattr(design, name))
        for method in (
            solve,
            mesh_for,
            design.Mesh.subdivide,
            wire,
            design.Solution.gain,
            design.Solution.far_field,
        ):
            self.assertIn("return", get_type_hints(method))

    def test_subdivision_changes_only_the_requested_counts(self):
        from tests.fixtures.antennas import doublet

        layout = doublet()
        seed = mesh_for(*layout, max_length_m=1, drive_parts=2)
        wires = seed.subdivide(wire_factor=np.int8(2))
        drive = seed.subdivide(drive_factor=3)
        both = wires.subdivide(drive_factor=3)
        self.assertEqual(both, drive.subdivide(wire_factor=2))
        self.assertEqual(seed, seed.subdivide())
        self.assertEqual(wires.drive_parts, 2)
        self.assertEqual(seed.counts, drive.counts)
        self.assertEqual(drive.drive_parts, 6)
        self.assertEqual([m.segment_count for m in (seed, wires, drive, both)], [50, 98, 54, 102])
        self.assertEqual(both, mesh_for(*layout, max_length_m=0.5, drive_parts=6))
        self.assertEqual(both.segment_count, len(both.segments))
        for name in ("wire_factor", "drive_factor"):
            for invalid in (0, -1, True, 1.5):
                with self.subTest(name=name, factor=invalid), self.assertRaises(ValueError):
                    seed.subdivide(**{name: invalid})

    def test_original_decks_match_after_mapping_the_physical_drive_interval(self):
        for name in ("half", "yagi"):
            deck = model(name).read_bytes()
            (reference,) = antsolve.simulate(deck).results
            length, x = (0.50, 0) if name == "half" else (0.49, 0.2)
            a, b = Point(x, 0, -length / 42), Point(x, 0, length / 42)
            wires = {
                "lower": wire(Point(x, 0, -length / 2), a, radius=0.001),
                "upper": wire(b, Point(x, 0, length / 2), radius=0.001),
            }
            counts = {"lower": (10,), "upper": (10,)}
            drive = Voltage(a, b)
            if name == "yagi":
                wires["reflector"] = wire(Point(0, 0, -0.26), Point(0, 0, 0.26), radius=0.001)
                wires["director"] = wire(Point(0.4, 0, -0.225), Point(0.4, 0, 0.225), radius=0.001)
                counts.update(reflector=(21,), director=(21,))
            mesh = mesh_for(wires, drive, counts=counts)
            with patch("antsolve.simulate", side_effect=AssertionError("no deck required")):
                s = solve(wires, drive, mesh=mesh, frequency_hz=299_792_458)
            self.assertIs(s.mesh, mesh)
            self.assertAlmostEqual(s.impedance_ohm.item(), reference.impedances[0], delta=1e-8)
            self.assertAlmostEqual(
                s.accepted_power_w.item(), reference.solution.accepted, places=11
            )
            # The physical compiler puts the driven span last. Compare all
            # segment currents in the original oriented deck order.
            order = [*range(10), -1, *range(10, 20)]
            if name == "yagi":
                order = [*range(20, 41), *order, *range(41, 62)]
            np.testing.assert_allclose(
                s.segment_currents_a[order].numpy(),
                reference.solution.currents,
                rtol=1e-8,
                atol=1e-12,
            )
            (rp,) = reference.observations
            directions = dict(azimuth_deg=rp.points[:, 1], elevation_deg=90 - rp.points[:, 0])
            fields = np.column_stack(s.far_field(**directions))
            np.testing.assert_allclose(fields, rp.values, rtol=1e-8, atol=1e-10)
            np.testing.assert_allclose(
                s.gain(**directions).numpy(),
                10 ** (rp.pattern.total_db / 10),
                rtol=1e-8,
                atol=1e-10,
            )

    def test_detached_layout_round_trip_and_live_derivatives(self):
        x = torch.tensor(3.0, dtype=torch.float64, requires_grad=True)
        radius = torch.tensor(0.001, dtype=torch.float64, requires_grad=True)
        a, b = Point(3, -0.05, 2), Point(3, 0.05, 2)
        left, right = Point(0, -0.05, 15), Point(0, 0.05, 15)
        wires = {
            "a": wire(a, Point(x, -0.05, 11), left, radius=radius),
            "b": wire(b, Point(x, 0.05, 11), right, radius=radius),
            "left": wire(left, Point(-10, -0.05, 15), radius=radius),
            "right": wire(right, Point(10, 0.05, 15), radius=radius),
        }
        drive = Voltage(a, b, peak_v=-2 + 0.5j, radius=0.0008)
        mesh = mesh_for(wires, drive, max_length_m=1, drive_parts=2)
        s = solve(
            dict(reversed(wires.items())),
            drive,
            mesh=mesh,
            frequency_hz=[7.1e6, 14.2e6],
            ground=Soil(13, 0.005),
        )
        self.assertEqual(s.segment_currents_a.shape, (2, len(mesh.segments)))
        dx, dr = torch.autograd.grad(s.segment_currents_a.abs().sum(), (x, radius))
        for grad in (dx, dr):
            self.assertTrue(torch.isfinite(grad))
            self.assertNotEqual(grad.item(), 0)
        with torch.no_grad():
            x.fill_(1)
            radius.fill_(0.002)
        wires.clear()
        s.wires.clear()
        self.assertEqual(s.wires["a"].radius, 0.001)
        self.assertEqual(s.wires["a"].points[1].x, 3.0)
        self.assertEqual(s.source.radius, 0.0008)
        self.assertEqual(s.source.peak_v, -2 + 0.5j)
        for name, arm, terminal in [("a", "left", s.source.minus), ("b", "right", s.source.plus)]:
            self.assertIs(s.wires[name].points[0], terminal)
            self.assertIs(s.wires[name].points[-1], s.wires[arm].points[0])
        replay = solve(s.wires, s.source, mesh=mesh, frequency_hz=s.frequency_hz, ground=s.ground)
        self.assertFalse(replay.impedance_ohm.requires_grad)
        torch.testing.assert_close(s.segment_currents_a, replay.segment_currents_a)
        torch.testing.assert_close(s.impedance_ohm, replay.impedance_ohm)
        diff = mesh_change(s, replay, azimuth_deg=60, elevation_deg=15)
        torch.testing.assert_close(diff.delta_r_e_theta_v, torch.zeros_like(diff.delta_r_e_theta_v))
