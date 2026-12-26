"""Run the public mesh guide and guard against misleading comparisons."""

from pathlib import Path
import re
from typing import get_type_hints
import unittest
from unittest.mock import patch
import warnings

import torch

from antsolve import Galerkin, NEC2, design
from antsolve.design import MeshStudy, PerfectGround, Point, StabilityWarning, Voltage, wire


class DesignSelectionTests(unittest.TestCase):
    def test_public_names(self):
        names = {"optimize_mesh", "MeshStudy", "StabilityWarning", "SeriesLoad", "PerfectGround"}
        self.assertFalse(names.difference(design.__all__))
        self.assertIs(get_type_hints(design.optimize_mesh)["return"], MeshStudy)

    def test_public_guide_with_both_solvers_and_an_unused_mesh(self):
        path = Path(__file__).resolve().parents[1] / "docs" / "meshing.md"
        blocks = re.findall(r"```python\n(.*?)```", path.read_text(encoding="utf-8"), flags=re.DOTALL)
        self.assertGreaterEqual(len(blocks), 3)
        scope = {}
        with warnings.catch_warnings(record=True) as messages, patch("builtins.print"):
            warnings.simplefilter("always", StabilityWarning)
            for block in blocks:
                exec(compile(block, str(path), "exec"), scope)
        warnings_seen = [m for m in messages if issubclass(m.category, StabilityWarning)]
        self.assertEqual(len(warnings_seen), 1)
        self.assertIn("impedance, gain unresolved", str(warnings_seen[0].message))

        free = scope["study"]
        self.assertIsInstance(free, MeshStudy)
        self.assertTrue(free.met)
        self.assertEqual((free.solution.solver, free.mesh.segment_count), ("default", 9))
        self.assertEqual(len(free.trials), 4)
        self.assertAlmostEqual(free.selected.impedance.fraction, 0.000495, places=7)
        self.assertAlmostEqual(free.selected.gain.fraction, 0.00000876, places=8)

        for name, dz, dg, extra, residual in (
            ("nec2", 0.06673, 0.05452, 0.06188, 0.022046),
            ("default", 0.000403, 0.0000515, 0.000598, 0.00000955),
        ):
            with self.subTest(method=name):
                result = scope["studies"][name]
                self.assertEqual(result.solution.solver, name)
                self.assertEqual(result.solution.ground, PerfectGround())
                self.assertEqual(result.solution.loads[0].resistance_ohm, 7.5)
                self.assertEqual(
                    (result.mesh.segment_count, len(result.trials)),
                    (18, 7) if name == "nec2" else (9, 4),
                )
                self.assertEqual(result.stop, "target" if name == "default" else "max_solves")
                self.assertEqual(result.met, name == "default")
                self.assertAlmostEqual(result.selected.impedance.fraction, dz, places=5)
                self.assertAlmostEqual(result.selected.gain.fraction, dg, places=5)
                self.assertEqual(scope["other"].segment_count, 43)
                self.assertTrue(all(t.segments < 43 for t in result.trials))
                change, imbalance = scope["checks"][name]
                self.assertEqual(change < result.stability, result.met)
                self.assertAlmostEqual(change, extra, places=5)
                self.assertAlmostEqual(imbalance, residual, places=6)


class SelectionInputTests(unittest.TestCase):
    def setUp(self):
        a, b = Point(-0.01, 0, 0.5), Point(0.01, 0, 0.5)
        self.wires = {
            "left": wire(Point(-0.25, 0, 0.5), a, radius=0.001),
            "right": wire(b, Point(0.25, 0, 0.5), radius=0.001),
        }
        self.drive = Voltage(a, b)
        self.mesh = design.mesh_for(self.wires, self.drive, max_length_m=0.06)

    def study(self, **kwargs):
        return design.optimize_mesh(
            self.wires, self.drive, mesh=self.mesh, frequency_hz=300e6, stability=0.01, **kwargs
        )

    def test_reject_a_callback_reusing_one_mesh_for_every_trial(self):
        def same_cuts(wires, source, **options):
            options["mesh"] = self.mesh
            return design.solve(wires, source, **options)

        # Repeating one solve would falsely report zero change on every probe.
        with self.assertRaisesRegex(ValueError, "supplied mesh"):
            self.study(solve=same_cuts)

    def test_default_mesh_study_over_a_perfect_conductor(self):
        ground = PerfectGround()
        # Use a relaxed target to check the actual four samples.
        options = dict(mesh=self.mesh, frequency_hz=300e6, stability=0.5, ground=ground)
        study = design.optimize_mesh(self.wires, self.drive, **options)
        self.assertTrue(study.met)
        self.assertEqual(len(study.trials), 4)
        for trial in study.trials:
            mesh = self.mesh.subdivide(wire_factor=trial.factor, drive_factor=trial.parts)
            result = Galerkin().solve(
                self.wires, self.drive, mesh=mesh, ground=ground, frequency_hz=300e6
            )
            self.assertAlmostEqual(result.impedance_ohm.item(), trial.samples[0].impedance_ohm)

    def test_tensor_directions_record_fixed_pairs_in_sample_order(self):
        for method in (NEC2(), Galerkin()):
            with self.subTest(solver=method.name):
                directions = torch.tensor([[70.0, 26.0], [120.0, 35.0]], requires_grad=True)
                study = design.optimize_mesh(
                    self.wires,
                    self.drive,
                    mesh=self.mesh,
                    frequency_hz=torch.tensor([290e6, 310e6]),
                    stability=0.5,
                    directions=directions,
                    solve=method.solve,
                    max_solves=4,
                )
                self.assertTrue(study.met)
                with torch.no_grad():
                    gains = study.solution.gain(
                        azimuth_deg=directions[:, 0], elevation_deg=directions[:, 1]
                    )
                    directions.zero_()
                self.assertEqual(study.directions, ((70.0, 26.0), (120.0, 35.0)))
                self.assertIn(study.selected.gain.direction, study.directions)
                for sample, row in zip(study.selected.candidate.samples, gains, strict=True):
                    torch.testing.assert_close(row.new_tensor(sample.gain), row)

    def test_actionable_solver_and_direction_errors(self):
        for options, message in (
            ({"solve": None}, r"solve=method\.solve"),
            ({"directions": (90, 30)}, "pairs"),
            ({"directions": torch.tensor(90.0)}, "pairs"),
            ({"directions": torch.tensor([[90, 30]]).to_sparse()}, "dense"),
            ({"directions": ((90, float("nan")),)}, "elevation"),
            ({"directions": ((torch.tensor([90.0]), 0),)}, "azimuth"),
            ({"directions": ((torch.tensor(0, device="meta"), 0),)}, "azimuth"),
            ({"directions": ((0, torch.tensor(True)),)}, "elevation"),
            ({"directions": ((0, torch.tensor(1j)),)}, "elevation"),
            ({"directions": ((0, torch.tensor(float("inf"))),)}, "elevation"),
            ({"directions": ((90, -1),), "ground": PerfectGround()}, "elevation"),
        ):
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, message):
                self.study(**options)
