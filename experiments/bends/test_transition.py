"""Controlled displacement of cuts along the two straight arm sections."""

from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

from . import geometry, tables


class TestTransition(unittest.TestCase):
    @unittest.skipUnless(find_spec("scipy"), "the transition study needs SciPy")
    def test_only_reposition_arm_nodes(self):
        from . import transition

        for q in (1, 2):
            base = geometry.doublet(q)
            for layout in ("one", "smooth"):
                t = transition.mesh(q, layout)
                np.testing.assert_array_equal(base.joint, t.joint)
                np.testing.assert_array_equal(base.tangent, t.tangent)
                np.testing.assert_array_equal(base.curvature, t.curvature)
                np.testing.assert_array_equal(base.drive, t.drive)
                self.assertTrue(np.all(t.length > 0))
                self.assertAlmostEqual(t.length.sum(), base.length.sum(), delta=1e-12)
                end = t.frame(np.arange(t.n), 1.0)[0]
                np.testing.assert_allclose(end[:-1], t.origin[1:], atol=1e-13, rtol=0)
                np.testing.assert_allclose(end[-1], base.frame(base.n - 1, 1.0)[0], atol=1e-13)
                changed = np.flatnonzero(np.linalg.norm(base.origin - t.origin, axis=1) > 1e-12)
                self.assertEqual(len(changed), 2 if layout == "one" else 2 * (7 * q - 1))
                self.assertTrue(np.all(abs(t.origin[changed, 0]) > 0.7))
                self.assertTrue(np.all(abs(t.origin[changed, 0]) < 9.7489))
                if layout == "one":
                    np.testing.assert_allclose(abs(t.origin[changed, 0]), 0.7 + 0.2 / q)

    @unittest.skipUnless(find_spec("scipy"), "the transition study needs SciPy")
    def test_charge_jump(self):
        from . import scan, surface, transition

        # Average over two shrinking strip widths. The bounded part has
        # a common limit, leaving only the log coefficient in the difference.
        delta = 2.5e-6
        radii = np.array([0.7, 0.8])
        halves = (radii[:, None] + delta * np.array([-1.0, -0.5, 0.5, 1.0])).ravel()
        for mode, expected in (
            ("original", (-79.44488, 0.0)),
            ("one", (-9.07232, -122.00126)),
            ("smooth", (-3.39944, 0.0)),
        ):
            sol = surface.solve(surface.integrate(transition.mesh(2, mode), 1, order=8))
            p, probe = scan._refine(sol, halves, upper_only=True)
            probe.weak = transition._work(probe, sol)
            strips = scan._strips(probe, halves, 10, upper_only=True, source=(sol, p))
            added = np.array([arm for _, arm, _ in strips]).reshape(2, 4)
            wide = added[:, 1:].sum(1) / (2 * delta)
            narrow = added[:, 2] / delta
            measured = (narrow - wide) / np.log(2.0)
            predicted = np.array([transition.arm_jump(sol, r) for r in radii])
            np.testing.assert_allclose(predicted * 1e6, expected, rtol=0, atol=0.0001)
            np.testing.assert_allclose(measured, predicted, rtol=0, atol=3e-10)

    def test_transition_evidence(self):
        folder = Path(__file__).parent / "evidence"
        summary = tables.read(folder, "transition")
        data = tables.read(folder, "transition_cuts")
        baseline = tables.read(folder, "scan")
        self.assertEqual(len(summary), 6)
        peaks = {}
        for row in summary:
            q, name = row["level"], row["layout"]
            rows = [r for r in data if r["level"] == q and r["layout"] == name]
            values = {float(r["half_m"]): float(r["upper_w"]) for r in rows}
            self.assertEqual(len(values), 152)
            for a, b in zip(rows, rows[1:]):
                change = float(b["added_arms_w"]) + float(b["added_feeder_w"])
                self.assertAlmostEqual(
                    float(b["upper_w"]) - float(a["upper_w"]), change, delta=1e-15
                )
            h = max(values, key=lambda k: abs(values[k]))
            self.assertEqual(h, float(row["peak_half_m"]))
            self.assertEqual(values[h], float(row["peak_w"]))
            peaks[q, name] = abs(values[h])
            if name == "original":
                for r in baseline:
                    if r["level"] == q and r["region"] == "upper" and float(r["half_m"]) in values:
                        self.assertAlmostEqual(
                            values[float(r["half_m"])], float(r["error_w"]), delta=1e-13
                        )
            if name == "one":
                outer = 0.7 + 0.2 / int(q)
                self.assertTrue(outer < h < outer + 0.08)
        for q in ("1", "2"):
            self.assertLess(peaks[q, "smooth"], peaks[q, "original"])
