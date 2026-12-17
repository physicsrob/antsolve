"""The installed wire interface and its agreement with the historical entry point."""

from pathlib import Path
from typing import get_type_hints
import unittest
from unittest.mock import patch

import numpy as np
import torch

import necneo
from necneo import design
from necneo.design import Point, Soil, Voltage, mesh_for, solve, wire
from necneo.design.diagnostics import mesh_change

MODELS = Path(__file__).resolve().parents[1] / "benchmarks" / "models"


class DesignAPITests(unittest.TestCase):
    def test_namespaces_and_experiment_aliases(self):
        from experiments import design as original
        from experiments.design import diagnostics

        names = {
            "Mesh",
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
        self.assertIsNot(design.Wire, necneo.Wire)
        self.assertIsNot(design.Solution, necneo.Solution)
        for name in design.__all__:
            get_type_hints(getattr(design, name))
        for name in original.__all__:
            self.assertIs(getattr(original, name), getattr(design, name))
        self.assertIs(diagnostics.mesh_change, mesh_change)
        for method in (solve, mesh_for, wire, design.Solution.gain, design.Solution.far_field):
            self.assertIn("return", get_type_hints(method))

    def test_original_decks_match_after_mapping_the_physical_drive_interval(self):
        for name in ("half", "yagi"):
            deck = (MODELS / f"{name}.nec").read_bytes()
            (reference,) = necneo.simulate(deck).results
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
            with patch("necneo.simulate", side_effect=AssertionError("no deck required")):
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
