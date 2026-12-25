"""Installed beam geometry, gain search and surface smoke checks."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from examples.installed_beam import (
    AZIMUTH_DEG, _rear_maximum, beam, directional_results, mast_current_at_cut,
    mast_sensitivity, solve, summarize,
)


class InstalledBeam(unittest.TestCase):
    def test_geometry_and_source_stay_fixed(self):
        bare, bare_passive = beam()
        loaded, loaded_passive = beam(boom=True)
        self.assertEqual(len(bare_passive), 2)
        self.assertEqual(len(loaded_passive), 3)
        installed = (loaded.surface, *loaded_passive)
        dimensions = (
            ((0, 0, -0.170), (0, 0, 0.170), 0.001),
            ((-0.140, 0, -0.180), (-0.140, 0, 0.180), 0.001),
            ((0.140, 0, -0.155), (0.140, 0, 0.155), 0.001),
            ((-0.210, 0.040, 0), (0.210, 0.040, 0), 0.006),
        )
        for tube, (start, end, radius) in zip(installed, dimensions, strict=True):
            np.testing.assert_allclose(tube.frame(0, 0)[0], start, atol=1e-10, rtol=0)
            np.testing.assert_allclose(tube.frame(tube.panels - 1, 1)[0], end, atol=1e-10, rtol=0)
            self.assertEqual(tube.a, radius)
            np.testing.assert_array_equal((tube.joint[0, 0], tube.joint[-1, 1]), (-1, -1))

        for first, second in zip((bare.surface, *bare_passive), installed[:3], strict=True):
            for name in ("origin", "tangent", "e1", "e2", "curvature", "length", "joint"):
                np.testing.assert_array_equal(getattr(first, name), getattr(second, name))
            self.assertEqual(first.m, second.m)
            self.assertEqual(first.a, second.a)
        np.testing.assert_array_equal(bare.drive, loaded.drive)
        active = np.flatnonzero(bare.drive)
        self.assertGreater(len(active), 0)
        np.testing.assert_array_equal(active, np.arange(active[0], active[-1] + 1))
        tube = bare.surface
        np.testing.assert_allclose(tube.frame(active[0], 0)[0], (0, 0, -0.007), atol=1e-10, rtol=0)
        np.testing.assert_allclose(tube.frame(active[-1], 1)[0], (0, 0, 0.007), atol=1e-10, rtol=0)
        self.assertTrue((tube.joint[active] > 0).all())
        self.assertTrue((bare.drive[active] > 0).all())
        self.assertAlmostEqual(float(bare.drive @ tube.length), 1.0, delta=1e-12)

    def test_mast_positions(self):
        port, fixed = beam(boom=True)
        for x_mm in (-70, 70, 95):
            with self.subTest(x_mm=x_mm):
                moved_port, passive = beam(boom=True, mast_x_mm=x_mm)
                for actual, expected in zip(
                    (moved_port.surface, *passive[:-1]), (port.surface, *fixed), strict=True,
                ):
                    np.testing.assert_array_equal(actual.origin, expected.origin)
                    np.testing.assert_array_equal(actual.length, expected.length)
                mast = passive[-1]
                np.testing.assert_allclose(mast.frame(0, 0)[0], (x_mm / 1000, 0.068, -0.800))
                np.testing.assert_allclose(
                    mast.frame(mast.panels - 1, 1)[0], (x_mm / 1000, 0.068, 0.100),
                )
                self.assertEqual(mast.a, 0.008)
                np.testing.assert_array_equal((mast.joint[0, 0], mast.joint[-1, 1]), (-1, -1))
                self.assertLessEqual(mast.length.max(), 0.030 + 1e-12)

    def test_fixed_panels_through_cutting_errors(self):
        for error in (-1, 0, 1):
            port, (rear, front) = beam(lengths_mm=(360 + error, 340 + error, 310 + error))
            self.assertEqual((rear.panels, port.surface.panels, front.panels), (12, 14, 12))

    def test_mast_contact_rejected(self):
        with patch("examples.installed_beam.ROD_X_MM", (-140, 0, 70)):
            with self.assertRaisesRegex(ValueError, "positive gap"):
                beam(boom=True, mast_x_mm=70, mast_y_mm=0)
        # At the specified y, changing x alone cannot cause contact.
        for y_mm, boom in ((9, False), (54, True)):
            with self.subTest(y_mm=y_mm), patch("examples.installed_beam.MAST_Y_MM", y_mm):
                with self.assertRaisesRegex(ValueError, "positive gap"):
                    beam(boom=boom, mast_x_mm=0)

    def test_flat_mast_end_clearance(self):
        beam(mast_x_mm=0, mast_y_mm=0, mast_top_mm=-171)
        beam(boom=True, mast_x_mm=0, mast_y_mm=40, mast_top_mm=-13)
        with self.assertRaisesRegex(ValueError, "positive gap"):
            beam(boom=True, mast_x_mm=218, mast_y_mm=46, mast_top_mm=0)

    def test_edited_mast_y_and_top(self):
        _, passive = beam(boom=True, mast_x_mm=95, mast_y_mm=75, mast_top_mm=-200)
        mast = passive[-1]
        np.testing.assert_allclose(mast.origin[0], (0.095, 0.075, -0.800))
        np.testing.assert_allclose(mast.frame(mast.panels - 1, 1)[0], (0.095, 0.075, -0.200))
        with self.assertRaisesRegex(ValueError, "above -300 mm"):
            beam(mast_x_mm=95, mast_top_mm=-300)

    def test_rear_maximum_between_samples_and_at_both_edges(self):
        for center, expected in ((136.25, 136.25), (89, 90), (271, 270)):
            with self.subTest(center=center):
                def gain(_solution, _rho, angles):
                    return -((torch.as_tensor(angles, dtype=torch.float64) - center) / 10)**2

                samples = gain(None, 0, AZIMUTH_DEG[1:]).tolist()
                with patch("examples.installed_beam.directional_results", gain):
                    value, angle = _rear_maximum(None, 0, samples)
                self.assertAlmostEqual(angle, expected, delta=0.005)
                self.assertAlmostEqual(value, -((expected - center) / 10)**2, delta=1e-6)
                if center != expected:
                    self.assertEqual(angle, expected)

    def test_coarse_mast_sensitivity(self):
        x_mm, step_mm = 95, 0.1
        discrimination, slope = mast_sensitivity(x_mm, m=0)

        nearby = []
        for x in (x_mm - step_mm, x_mm + step_mm):
            result = solve(*beam(boom=True, mast_x_mm=x, m=0))
            wanted, other = directional_results(result, 0, (0, 135))
            nearby.append((wanted - other).item())
        lo, hi = nearby
        self.assertIs(type(discrimination), float)
        self.assertIs(type(slope), float)
        self.assertAlmostEqual(discrimination, (hi + lo) / 2, delta=1e-3)
        secant = (hi - lo) / (2 * step_mm)
        self.assertAlmostEqual(slope, secant, delta=2e-5 + 0.02 * abs(secant))

    def test_coarse_surface_smoke(self):
        port, passive = beam(boom=True, mast_x_mm=95)
        result = solve(port, passive)
        body = result.currents[-1]
        np.testing.assert_array_equal(body.surface.origin, passive[-1].origin)
        current = mast_current_at_cut(body)
        metrics = summarize(result, mast_current=current)
        self.assertEqual(result.voltage.item(), 1.0 + 0j)
        self.assertGreater(metrics["accepted_power_w"], 0)
        self.assertLess(abs(metrics["energy_error"]), 0.05)
        self.assertGreater(abs(current), 0)
        self.assertEqual(metrics["mast_current_a"], current)
        for key in ("swr", "gain_0_dbi", "gain_135_dbi", "rear_gain_dbi"):
            self.assertTrue(np.isfinite(metrics[key]), key)
