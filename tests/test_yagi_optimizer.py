"""Check all five geometry derivatives and validate the fitted antenna on new cuts."""

from pathlib import Path
import runpy
import unittest

import torch

from antsolve import DefaultSolver, NEC2
from antsolve.design.diagnostics import power_balance

EXAMPLE = runpy.run_path(str(Path(__file__).resolve().parents[1] / "examples" / "optimize_yagi.py"))


class YagiOptimizer(unittest.TestCase):
    def test_physical_gradient_against_centered_differences(self):
        method, mesh = DefaultSolver(), EXAMPLE["cuts"](7)

        def mean_db(dimensions):
            return EXAMPLE["realized_gain_db"](method, dimensions, mesh).mean()

        start = EXAMPLE["START"]
        x = start.clone().requires_grad_()
        (gradient,) = torch.autograd.grad(mean_db(x), x)
        step = 1e-5  # 10 micrometres along each physical coordinate
        directions = torch.eye(5, dtype=start.dtype)
        centered = torch.stack(
            [
                (mean_db(start + step * e) - mean_db(start - step * e)) / (2 * step)
                for e in directions
            ]
        )
        self.assertTrue((centered.abs() > 1).all())
        torch.testing.assert_close(gradient, centered, rtol=2e-5, atol=1e-5)

    def test_optimized_gain_survives_new_cuts_and_both_solvers(self):
        start = EXAMPLE["START"]
        gain_db = EXAMPLE["realized_gain_db"]
        method = DefaultSolver()
        training = EXAMPLE["cuts"](7)
        check = EXAMPLE["cuts"](11)
        self.assertEqual((training.segment_count, check.segment_count), (45, 69))
        tuned = EXAMPLE["optimize"](method, training)
        changes = (tuned - start).abs()
        self.assertTrue((changes <= EXAMPLE["MAX_CHANGE"]).all())
        self.assertTrue((changes > 0.001).all())
        fitted = gain_db(method, tuned, training)
        self.assertGreater((fitted - gain_db(method, start, training)).mean().item(), 1.5)

        for solver in (method, NEC2()):
            with self.subTest(solver=solver.name):
                before = gain_db(solver, start, check)
                after = gain_db(solver, tuned, check)
                self.assertGreater((after - before).mean().item(), 1.5)
                self.assertGreater(after.min().item(), 7.0)
                torch.testing.assert_close(after, fitted, rtol=0, atol=0.2)

                # Independent match factor from power delivered by a 50-ohm source.
                station = solver.solve(
                    *EXAMPLE["yagi"](tuned), frequency_hz=EXAMPLE["FREQUENCY_HZ"], mesh=check
                )
                z = station.impedance_ohm
                delivered = 4 * 50 * z.real / (z + 50).abs().square()
                forward = station.gain(azimuth_deg=0, elevation_deg=0)
                torch.testing.assert_close(after, 10 * (forward * delivered).log10())
                balance = power_balance(station)
                self.assertLess((balance.residual_w / balance.accepted_w).abs().max().item(), 0.01)


if __name__ == "__main__":
    unittest.main()
