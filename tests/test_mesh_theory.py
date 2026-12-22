"""Analytic and numerical controls for the signed line-work experiment."""

import unittest

import numpy as np
import torch

from compatibility.validation.mesh.fixtures import cases
from compatibility.validation.mesh.theory import ETA, K, account, doublet_regions, spectrum
from antsolve.kernels import Geometry, Plan


class PowerIdentityTests(unittest.TestCase):
    def test_hertzian_limit(self):
        # In wavelengths. A unit-current element has angular mean sin²(theta) = 2/3.
        h, a = 1e-6, 1e-8
        g = Geometry(
            *(
                torch.tensor(v, dtype=torch.float64)
                for v in ([[0, 0, 0]], [[0, 0, 1]], [h], [a], 2.4)
            )
        )
        abc = torch.tensor([[1], [0], [0]], dtype=torch.complex128)
        far, _, upper, bessel = spectrum(g, abc, 12, True)
        self.assertAlmostEqual(far / (ETA * (K * h) ** 2 / (12 * np.pi)), 1, places=10)
        # sin⁴(theta) / sin²(theta) in angular means gives 4/5.
        for value in (upper, bessel):
            self.assertAlmostEqual(value / (far * (K * a) ** 2 / 5), 1, places=10)

    def test_wrong_current_still_conserves_exterior_power(self):
        p = Plan(cases()["half"])
        g = p.geometry()
        abc = tuple(2 * v for v in p.solve(g)[-1])
        power, tube, variation = account(p, g, abc, 16, straight=True)
        self.assertGreater(power["far_W"], 1.9 * power["accepted_W"])
        self.assertLess(abs(tube["tube_minus_far_W"]), 1e-12)
        self.assertLess(abs(tube["operator_minus_bessel_W"]), 1e-12)
        self.assertLess(abs(power["closure_W"]), 1e-14)
        self.assertEqual(variation.shape, (p.n,))
        self.assertGreaterEqual(
            max(tube["edge_passive_V_m"], tube["edge_drive_V_m"]), tube["edge_bound_V_m"]
        )

    def test_unit_ball_bounds_on_a_bend(self):
        p = Plan(cases()["bend"])
        g = p.geometry()
        abc = p.solve(g)[-1]
        power, tube, _ = account(p, g, abc, 16)
        self.assertIsNone(tube)
        self.assertLess(power["spectral_lower_W"], power["operator_W"])
        self.assertLess(power["operator_W"], power["spectral_upper_W"])
        with self.assertRaisesRegex(ValueError, "along"):
            account(p, g, abc, 16, straight=True)

    def test_doublet_region_partition(self):
        p = Plan(cases()["doublet"])
        segments = np.ones(p.n)
        regions = doublet_regions(p, p.geometry(), segments)
        self.assertEqual(sum(regions.values()), p.n - len(p.feeds))
        for name in ("arm_joint_W", "line_joint_W", "line_feed_W"):
            self.assertEqual(regions[name], 2)


if __name__ == "__main__":
    unittest.main()
