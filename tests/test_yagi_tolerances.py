"""Check the tolerance example against its geometry, direct solves and build records."""

from contextlib import redirect_stdout
import csv
from io import StringIO
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np
import torch

from antsolve import NEC2

ROOT = Path(__file__).resolve().parents[1]
GUIDE = (ROOT / "docs/tolerances.md").read_text("utf-8")
RESULTS = ROOT / "examples/data"
# The independent archive check imports the library from the wheel.
with patch.object(sys, "path", [*sys.path, str(ROOT)]):
    from examples import yagi_tolerances as demo


class Tolerances(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.addClassCleanup(torch.set_num_threads, torch.get_num_threads())
        torch.set_num_threads(1)
        cls.cuts = demo.yagi.mesh(23)
        cls.slopes = demo.swr_slopes(demo.REDESIGN, cls.cuts)

    def test_physical_slopes(self):
        # These coordinates are millimetres, including a tip-to-tip driven length.
        def swr(mm):
            return demo.yagi.response(
                *demo.dimensions(mm), self.cuts, demo.yagi.TARGET_MHZ, [0, 180], solver=NEC2()
            )[2]

        h = 0.001
        for i, step in enumerate(torch.eye(26, dtype=torch.float64) * h):
            with self.subTest(dimension=i):
                delta = swr(demo.REDESIGN + step) - swr(demo.REDESIGN - step)
                torch.testing.assert_close(self.slopes[:, i], delta / (2 * h), atol=2e-7, rtol=1e-5)

    def test_tolerance_allocation(self):
        bounds, shares = demo.cut_plan(self.slopes)
        expected = torch.ones_like(demo.REDESIGN)
        expected[2:4] = 0.5
        torch.testing.assert_close(bounds, expected)
        self.assertAlmostEqual(shares.sum().item(), 1.0)
        self.assertAlmostEqual(shares[2:4].sum().item(), 0.670045, places=5)
        uniform, _ = demo.cut_plan(self.slopes, tighten=0)
        torch.testing.assert_close(uniform, torch.ones_like(uniform))

    def test_change_of_rear_lobe(self):
        x = demo.REDESIGN.clone().requires_grad_()
        rear = demo.yagi.response(
            *demo.dimensions(x), self.cuts, x.new_tensor([435]), demo.REAR, solver=NEC2()
        )[0]
        self.assertEqual(demo.REAR[1 + rear.argmin()], 164)
        slope = torch.autograd.grad(rear.min(), x)[0][6]
        self.assertAlmostEqual(slope.item(), 1.33, places=2)
        changed = demo.REDESIGN.clone()
        changed[6] += 1
        after = demo.yagi.response(
            *demo.dimensions(changed), self.cuts, x.new_tensor([435]), demo.REAR, solver=NEC2()
        )[0]
        self.assertEqual(demo.REAR[1 + after.argmin()], 96)
        self.assertAlmostEqual(after.min().item() - rear.min().item(), -0.7856, places=4)

    def test_csv_contains_both_signs_and_26_dimensions(self):
        output = StringIO()
        with patch.object(sys, "argv", ["yagi_tolerances.py", "--csv"]), redirect_stdout(output):
            demo.main()
        rows = list(csv.DictReader(StringIO(output.getvalue())))
        self.assertEqual([r["element"] for r in rows], demo.ELEMENTS + demo.ELEMENTS[1:-1])
        self.assertEqual([r["dimension"] for r in rows], ["length"] * 14 + ["position"] * 12)
        self.assertEqual([float(r["nominal_mm"]) for r in rows], demo.REDESIGN.tolist())
        self.assertEqual(
            [r["element"] for r in rows if float(r["bound_mm"]) < 1], ["Director 1", "Director 2"]
        )
        for i in (3, 6, 15):
            for sign, shift in (("minus", -1), ("plus", 1)):
                changed = demo.REDESIGN.clone()
                changed[i] += shift
                fields = ["swr", "front_to_rear_db", "realized_dbi"]
                result = [float(rows[i][f"{k}_435_{sign}_1mm"]) for k in fields]
                np.testing.assert_allclose(
                    result, demo.at_435(changed, self.cuts), atol=5.1e-7, rtol=0
                )

    def test_training_scenarios(self):
        nominal = demo.training_errors(False)
        self.assertEqual(nominal.shape, (1, 26))
        self.assertEqual(nominal.abs().max().item(), 0)
        samples = demo.training_errors(True)
        self.assertEqual(samples.shape, (11, 26))
        torch.testing.assert_close(samples[:1], nominal)
        torch.testing.assert_close(samples[1:6], -samples[6:])
        self.assertLessEqual(samples.abs().max().item(), 1)
        torch.testing.assert_close(samples, demo.training_errors(True))
        x = demo.REDESIGN.clone().requires_grad_()
        cuts = demo.yagi.mesh(21)
        loss = demo.objective(x + samples[1], cuts)
        slope = torch.autograd.grad(loss, x)[0]
        # Include all lengths and positions in the directional check.
        h = 1e-4
        dx = samples[2]
        point = x.detach() + samples[1]
        delta = demo.objective(point + h * dx, cuts) - demo.objective(point - h * dx, cuts)
        torch.testing.assert_close(slope @ dx, delta / (2 * h), atol=1e-6, rtol=1e-5)

    def test_dimensions_match_the_decks(self):
        for name, mm in (
            ("redesign", demo.REDESIGN),
            ("robust", demo.ROBUST),
            ("margin", demo.HIGHER_GAIN),
        ):
            position, length = demo.dimensions(mm)
            deck = (ROOT / f"examples/yagi-{name}.nec").read_text("ascii")
            wires = [
                list(map(float, row.split()[1:]))
                for row in deck.splitlines()
                if row.startswith("GW ")
            ]
            expected = []
            for i, (p, h) in enumerate(zip(position / 1000, length / 2000, strict=True)):
                spans = (
                    [(23, -h, h)]
                    if i != 1
                    else [(11, -h, -0.006), (1, -0.006, 0.006), (11, 0.006, h)]
                )
                for n, low, high in spans:
                    expected.append([len(expected) + 1, n, p, 0, low, p, 0, high, 0.002])
            np.testing.assert_array_equal(wires, expected)
            self.assertEqual(
                deck.splitlines()[-5:],
                ["GE 0", "FR 0 41 0 0 430 0.25", "EX 0 3 1 0 1", "RP 0 1 361 1000 90 0 0 1", "EN"],
            )

    def test_cut_lists(self):
        for i, name in enumerate(demo.ELEMENTS):
            row = [name]
            for mm in (demo.REDESIGN, demo.ROBUST):
                positions, lengths = demo.dimensions(mm)
                position = "fixed" if i in (0, 13) else "±1"
                bound = "±0.5" if mm is demo.REDESIGN and i in (2, 3) else "±1"
                row += [f"{positions[i]:g} {position}", f"{lengths[i]:g} {bound}"]
            self.assertIn("| " + " | ".join(row) + " |", GUIDE)

    def test_observed_variance(self):
        with (RESULTS / "yagi_swr.csv").open(encoding="ascii") as stream:
            rows = list(csv.DictReader(stream))
        score = self.slopes.square().sum(0).numpy()
        for plan, indices, label in [
            ("redesign", [], "None"),
            ("reflector_driven", [0, 1], "Reflector and driven element"),
            ("first_directors", [2, 3], "Directors 1 and 2"),
        ]:
            sample = [r for r in rows if r["plan"] == plan]
            self.assertEqual([int(r["draw"]) for r in sample], list(range(1, 257)))
            measured = sum(
                np.var([float(r[f"swr_{f}"]) for r in sample], ddof=1) for f in (430, 435, 440)
            )
            bound = np.ones(26)
            bound[indices] = 0.5
            predicted = score @ bound**2 / 3
            self.assertIn(f"| {label} | {predicted:.5f} | {measured:.5f} |", GUIDE)
            if not indices:
                initial = measured
            else:
                self.assertIn(f"{1 - measured/initial:.1%}", GUIDE)

    def test_recorded_builds(self):
        with (RESULTS / "yagi_builds.csv").open(encoding="ascii") as stream:
            rows = list(csv.DictReader(stream))
        with (RESULTS / "yagi_swr.csv").open(encoding="ascii") as stream:
            spot = list(csv.DictReader(stream))
        common = ("redesign", "reflector_driven", "first_directors")
        subset = [row for row in rows if row["plan"] in common]
        for sample, band in zip(spot, subset, strict=True):
            for key in ("seed", "draw", "plan"):
                self.assertEqual(sample[key], band[key])
            peak = max(float(sample[f"swr_{mhz}"]) for mhz in (430, 435, 440))
            self.assertLessEqual(peak, float(band["max_swr"]))

        labels = {
            "redesign": "Redesign, all ±1 mm",
            "reflector_driven": "Reflector and driven lengths ±0.5 mm",
            "first_directors": "Directors 1 and 2 lengths ±0.5 mm",
            "nominal_only": "Refit at exact dimensions, all ±1 mm",
            "robust": "Refit with errors, all ±1 mm",
        }
        self.assertEqual(len(rows), 256 * len(labels))
        for plan, label in labels.items():
            sample = [r for r in rows if r["plan"] == plan]
            self.assertEqual([int(r["draw"]) for r in sample], list(range(1, 257)))
            self.assertEqual({r["seed"] for r in sample}, {"20261220"})
            rear = np.array([float(r["min_rejection_db"]) for r in sample])
            gain = np.array([float(r["min_realized_dbi"]) for r in sample])
            swr = np.array([float(r["max_swr"]) for r in sample])
            passed = (rear >= 25) & (gain >= 16) & (swr <= 1.5)
            self.assertIn(
                f"| {label} | {passed.sum()} | {(rear < 25).sum()} | {(gain < 16).sum()} | {(swr > 1.5).sum()} |",
                GUIDE,
            )

    def test_figures_match_records(self):
        folder = ROOT / "docs/figures"
        figures = runpy.run_path(str(folder / "generate_builds.py"))["figures"]()
        for filename, svg in figures.items():
            self.assertIn(f"figures/{filename}", GUIDE)
            self.assertEqual((folder / filename).read_text("utf-8"), svg)
            self.assertEqual(len(ET.fromstring(svg).findall(".//{*}circle")), 3 * 256)
