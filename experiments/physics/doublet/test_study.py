"""Check signs, held-out harmonic errors and cross-mesh sensitivity."""

import unittest

import numpy as np

from . import study


class DoubletTest(unittest.TestCase):
    def test_physical_currents(self):
        # The original common-current table was assembled independently of
        # the angular samples, for both arm orientations.
        saved = study.mean_currents()
        for level, step, z, plus, minus in study.rings():
            if not step:
                np.testing.assert_allclose(plus, -minus, rtol=0, atol=2e-14)
            if z == 8 and level <= 2:
                row = saved[level, 2, step]
                cm, dm = (plus[0] + minus[0]) / 2, (plus[0] - minus[0]) / 2
                for prefix, sign in (("", 1), ("reversed_", -1)):
                    self.assertLess(abs(study.phasor(row, prefix + "cm8") - sign * cm), 2e-13)
                    self.assertLess(abs(study.phasor(row, prefix + "dm8") - dm), 2e-13)

    def test_angle_and_rms(self):
        # Sample the facing frames directly and compare angular integration
        # with the analytic RMS of each observed Fourier residual.
        angle = np.arange(16) * (2 * np.pi / 16)
        basis = np.array([np.cos(angle), np.cos(2 * angle), np.sin(angle), np.sin(2 * angle)])
        theory = study.shapes()
        for (_, _, _, mode, amps), r in zip(study.modes(), study.profiles(), strict=True):
            a = amps[1:] / amps[0]
            target = theory[mode] @ basis[:2]
            measured = a @ basis
            rms = np.sqrt(np.mean(abs(measured - target) ** 2))
            self.assertAlmostEqual(rms, r["static_rms"], delta=1e-13)

    def test_interchange_slopes(self):
        rows = {(r["level"], r["m"]): r for r in study.sensitivity()}

        def slope(level, order):
            r = rows[level, order]
            return complex(r["slope_real_a_m"], r["slope_imag_a_m"])

        self.assertLess(max(r["step_change_rel"] for r in rows.values()), 1e-5)
        self.assertLess(abs(slope(2, 2) / slope(2, 1) - 1), 1e-6)
        self.assertGreater(abs(slope(2, 2) / slope(2, 0) - 1), 1e-5)
        self.assertLess(abs(slope(3, 1) / slope(2, 1) - 1), 1e-4)
        self.assertTrue(all(0.02 < r["linear_1m_rel"] < 0.05 for r in rows.values()))
        for r in study.triangles():
            self.assertLess(r["full_first_rel"], 1e-6)
            self.assertGreater(r["full_circle_rel"], 1e-3)
            self.assertLess(r["correction_rel"], 0.15)

    def test_equal_arm_readout(self):
        rows = [r for r in study.midpoint() if not r["exchange_m"]]
        self.assertEqual(len(rows), 3)
        for r in rows:
            self.assertLess(r["matched_x_abs_a"], 1e-13)
            self.assertTrue(0.28 < r["same_error_per_5mm"] < 0.32)

    def test_held_out_second_cosine(self):
        rows = {(r["level"], r["exchange_m"], r["z_m"], r["mode"]): r for r in study.profiles()}
        for step in (0.005, 1):
            for mode in ("C", "D"):
                for z in (4, 8, 12):
                    r = rows[1, step, z, mode]
                    self.assertLess(r["c2_from_c1_rel"], 1.4e-4)
                    self.assertLess(r["tail_rms"], 2e-4 * r["first_rms"])
                self.assertGreater(rows[1, step, 14.98, mode]["c2_from_c1_rel"], 0.7)
            middle = rows[1, step, 8, "C"]
            self.assertLess(middle["static_rms"], 1e-4)
            self.assertGreater(middle["differential_rms"], middle["uniform_rms"])
            self.assertLess(middle["c2_from_c1_rel"], middle["c2_from_d_rel"] / 40)
            self.assertGreater(rows[1, step, 1.01, "C"]["c1_real"], 0)
        for level in (1, 2, 3):
            self.assertLess(rows[level, 0, 14.98, "D"]["c2_real"], 0)
            self.assertLess(rows[level, 0, 8, "D"]["c2_from_c1_rel"], 3e-5)

    def test_midpoint_sampling(self):
        angles = np.arange(4) * (np.pi / 2)
        basis = np.array(
            [np.ones(4), np.cos(angles), np.cos(2 * angles), np.sin(angles), np.sin(2 * angles)]
        )
        samples = [r for r in study.rings() if r[2] == 8]
        for (_, _, _, plus, minus), r in zip(samples, study.midpoint(), strict=True):
            a, b = plus @ basis, minus @ basis
            self.assertAlmostEqual(abs((a[1] + b[3]) / 2), r["same_x_abs_a"], delta=1e-15)
            self.assertAlmostEqual(abs((a[1] + b[1]) / 2), r["matched_x_abs_a"], delta=1e-15)
            self.assertAlmostEqual(abs(np.mean(a + b) / 2), r["cm_abs_a"], delta=1e-15)

    def test_unscaled_shapes_and_evidence(self):
        columns = np.column_stack(list(study.shapes().values()))
        self.assertTrue(1.2e5 < np.linalg.cond(columns) < 1.3e5)
        for generate in (study.profiles, study.sensitivity, study.midpoint, study.triangles):
            saved = study.tables.read(study.EVIDENCE, generate.__name__)
            for a, b in zip(generate(), saved, strict=True):
                self.assertEqual(a.keys(), b.keys())
                for key, value in a.items():
                    if isinstance(value, str):
                        self.assertEqual(value, b[key])
                    else:
                        self.assertTrue(np.isclose(value, float(b[key]), rtol=1e-8, atol=1e-13))
