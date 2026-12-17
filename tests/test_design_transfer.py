"""Trace both the decisions and the exceptions back to the frozen designs."""

from io import StringIO
import math
from statistics import mean
import unittest

import numpy as np
import torch

from experiments.design import results
from experiments.design.problems import PROBLEMS
from experiments.design.rebuild import EVIDENCE, MESHES, frequencies, training
from experiments.design.station import frequencies_hz
from experiments.design.switch import crossing


class TransferTests(unittest.TestCase):
    def test_every_step_per_frequency_and_mesh(self):
        rows = results.rows("transfer.csv")
        self.assertEqual(len(rows), 775)
        paths = dict(training())
        for p in PROBLEMS:
            for k, parts in MESHES:
                series = results.on_mesh(rows, k, parts, p.name)
                mesh = p.mesh(k, parts)
                fs = frequencies(p.name)
                for t in paths[p.name]:
                    block = series[t.step * len(fs) : (t.step + 1) * len(fs)]
                    self.assertEqual([float(r["MHz"]) for r in block], list(fs))
                    score = mean(float(r["metric"]) for r in block)
                    if k == 1:
                        self.assertAlmostEqual(score, t.training_score, delta=1e-7)
                    for r in block:
                        self.assertEqual(int(r["step"]), t.step)
                        self.assertEqual(int(r["segments"]), len(mesh.segments))
                        self.assertEqual(int(r["selected"]), int(t.selected))
                        self.assertAlmostEqual(float(r["score"]), score, delta=1e-10)
                        self.assertEqual(bool(r["far_over_input"]), p.ground is None)
                        z = complex(float(r["R_ohm"]), float(r["X_ohm"]))
                        pin = float(r["accepted_W"])
                        self.assertGreater(pin, 0)
                        self.assertTrue(math.isclose(pin, 0.5 * (1 / z).real, rel_tol=1e-10))

    def test_selected_score_and_slope_via_physical_api(self):
        slopes = results.rows("derivatives.csv")
        self.assertEqual(len(slopes), 60)
        paths = dict(training())
        for p in PROBLEMS:
            (selected,) = (t for t in paths[p.name] if t.selected)
            for k, parts in MESHES:
                mesh = p.mesh(k, parts)
                records = results.on_mesh(slopes, k, parts, p.name)
                for t in (paths[p.name][0], selected):
                    x = torch.tensor(t.values, dtype=torch.float64, requires_grad=True)
                    score, _ = p.evaluate(x, mesh)
                    (slope,) = torch.autograd.grad(score, x)
                    entries = [r for r in records if int(r["step"]) == t.step]
                    self.assertEqual(tuple(r["variable"] for r in entries), p.variables)
                    for i, r in enumerate(entries):
                        self.assertAlmostEqual(score.item(), float(r["score"]), delta=1e-7)
                        np.testing.assert_allclose(
                            slope[i].item(), float(r["autograd_per_m"]), rtol=1e-6, atol=1e-8
                        )
                        for size, field in ((1, "fd_h_per_m"), (0.5, "fd_half_per_m")):
                            h = float(r["h_m"]) * size
                            ratio = float(r[field]) / float(r["autograd_per_m"])
                            self.assertGreater(ratio, 0)
                            # Check both sides of the observed switch explicitly.
                            if (
                                p.name == "doublet"
                                and k == 4
                                and t.selected
                                and abs(crossing(t.values, i)) < h
                            ):
                                self.assertGreater(abs(ratio - 1), 1e-3)
                            else:
                                self.assertLess(abs(ratio - 1), 1e-5)

    def test_step_direction_reversals_and_ties(self):
        self.assertEqual(results.direction(0, 1e-10), 0)
        self.assertEqual(results.direction(-2, -2 + 1.5e-10), 0)
        self.assertEqual(results.direction(1, 1 - 3e-10), -1)
        checks = [r for r in results.comparisons() if r["factor"] > 1]
        self.assertEqual(len(checks), 12)
        for r in checks:
            self.assertGreater(r["predicted_first_delta"], 0)
            self.assertEqual((r["first_sign"], r["selected_sign"]), (1, 1))
        self.assertEqual(sum(r["adjacent_nonties"] for r in checks), 292)
        self.assertEqual(sum(r["reversals"] for r in checks), 26)
        self.assertEqual(sum(r["best_step"] != r["selected_step"] for r in checks), 8)

    def test_station_sweep_includes_independent_three_frequency_replays(self):
        station = results.rows("station.csv")
        self.assertEqual(len(station), 630)
        transfer = results.rows("transfer.csv")
        expected = frequencies_hz().numpy() / 1e6
        for k, parts in MESHES:
            by_step = results.on_mesh(station, k, parts)
            original = results.on_mesh(transfer, k, parts, "doublet")
            for step in (0, 13):
                sweep = [r for r in by_step if int(r["step"]) == step]
                np.testing.assert_allclose([float(r["MHz"]) for r in sweep], expected, rtol=1e-12)
                for t in original:
                    if int(t["step"]) != step:
                        continue
                    (r,) = (r for r in sweep if float(r["MHz"]) == float(t["MHz"]))
                    for key in ("R_ohm", "X_ohm", "accepted_W", "gain_60_15"):
                        ref = t["metric" if key == "gain_60_15" else key]
                        np.testing.assert_allclose(float(r[key]), float(ref), rtol=1e-7)
        for band in results.bands():
            if band["band_m"] == "equal":
                self.assertGreater(band["delta_dB"], 0)
            elif band["band_m"] == 20:
                self.assertLess(band["max_dB"], 0)
            else:
                self.assertGreater(band["min_dB"], 0)

    def test_derived_tables_reproduce(self):
        for fn, filename in ((results.comparisons, "summary.csv"), (results.bands, "bands.csv")):
            stream = StringIO()
            results.report(fn(), stream)
            self.assertEqual(stream.getvalue(), (EVIDENCE / filename).read_text())
