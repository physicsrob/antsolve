"""The power scan must leave the original current unchanged."""

import csv
from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

from experiments.bends import geometry, local


class TestScan(unittest.TestCase):
    @unittest.skipUnless(find_spec("scipy"), "surface quadrature needs SciPy")
    def test_preserve_current_and_divergence(self):
        from experiments.bends import scan, surface, transition

        original = surface.solve(surface.integrate(geometry.doublet(), 1, order=8))
        halves = np.array([0.3, 0.5, 0.7, 0.72])
        p, probe = scan._refine(original, halves)
        t = original.tube
        v = probe.tube
        du = v.length / t.length[p]
        u0 = np.sum((v.origin - t.origin[p]) * t.tangent[p], axis=1) / t.length[p]

        def evaluate(sol, rows, u):
            axial = sol.axial[rows]
            value = (1 - u[:, None]) * axial[:, 0] + u[:, None] * axial[:, 1]
            value[:, 0] += 4 * u * (1 - u) * sol.bubble[rows]
            div = local._divergence(sol)[rows]
            div[:, 0] += 4 * (1 - 2 * u) * sol.bubble[rows] / sol.tube.length[rows]
            return value, div

        x = np.full(v.n, 0.37)
        expected = evaluate(original, p, u0 + du * x)
        actual = evaluate(probe, np.arange(v.n), x)
        np.testing.assert_allclose(expected, actual, atol=5e-13, rtol=1e-12)
        np.testing.assert_array_equal(probe.hoop, original.hoop[p])
        probe.weak = scan._work(probe, 8)
        work = np.zeros_like(original.weak)
        np.add.at(work, p, probe.weak)
        np.testing.assert_allclose(work, original.weak, atol=1e-12, rtol=1e-10)
        results = {(f.region, f.half): f for f, _, _ in scan._strips(probe, halves, 8)}
        for f in local.regions(original, order=8):
            self.assertAlmostEqual(results[f.region, f.half].error, f.error, delta=1e-12)
        # Test the less expensive rectangular calculation against a full
        # repartition on both the source and test sides.
        cross = transition._work(probe, original)
        np.testing.assert_allclose(cross, probe.weak, atol=1e-12, rtol=1e-10)
        probe.weak = cross
        for f, _, _ in scan._strips(probe, halves, 12, source=(original, p)):
            self.assertAlmostEqual(results[f.region, f.half].error, f.error, delta=1e-12)

    def test_scan_evidence(self):
        path = Path(__file__).parent / "evidence" / "scan.csv"
        with path.open() as data:
            rows = list(csv.DictReader(data))
        for level in ("1", "2"):
            for region in ("upper", "drive"):
                records = [r for r in rows if r["level"] == level and r["region"] == region]
                baseline = {}
                for order, count in (("8", 48), ("10", 9)):
                    cuts = [r for r in records if r["work_order"] == order]
                    self.assertEqual(len(cuts), count)
                    prev = None
                    for r in cuts:
                        h = float(r["half_m"])
                        err = float(r["error_w"])
                        change = float(r["added_arms_w"]) + float(r["added_feeder_w"])
                        self.assertAlmostEqual(
                            change, 0.0 if prev is None else err - prev, delta=1e-15
                        )
                        self.assertLess(float(r["work_change_l1_w"]), 1e-14)
                        if order == "8":
                            baseline[h] = err
                        else:
                            self.assertAlmostEqual(baseline[h], err, delta=1e-14)
                        prev = err
                if region == "upper":
                    self.assertLess(baseline[0.72], -1e-6)
                    self.assertGreater(abs(baseline[0.72]), 9 * abs(baseline[0.5]))
