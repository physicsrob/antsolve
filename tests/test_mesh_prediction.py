"""Coarse PEC surface diagnostics. No solver acceptance thresholds."""

import csv
import math
import unittest

import numpy as np

from compatibility.validation.mesh import fixtures, predict


class PredictionTests(unittest.TestCase):
    def test_probe_area_and_exterior_locations(self):
        center = np.array([2.0, 3.0, 5.0])
        tangent = np.array([2.0, -2.0, -1.0]) / 3
        a = 0.001
        lengths = {math.dist(w.a, w.b) / w.n for m in fixtures.cases().values() for w in m.wires}
        for length in lengths:
            for _, order, offset in predict.RULES:
                points, n, area = predict.probes(center, tangent, length, a, order, offset)
                self.assertTrue((area > 0).all())
                # Compare the quadrature weights with the exact retained lateral area.
                ratio = area.sum() * len(n) / (2 * math.pi * a * (length - 4 * a))
                self.assertLess(abs(ratio - 1), 3e-4 if order == 4 else 1e-11)
                axis = points - center - (a + offset) * n
                np.testing.assert_allclose(np.cross(axis, tangent), 0, atol=2e-15)
                self.assertLess(abs(axis @ tangent).max(), length / 2 - 2 * a)
                np.testing.assert_allclose(n.mean(0), 0, atol=2e-15)
                np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1, atol=2e-15)
        with self.assertRaises(ValueError):
            predict.probes(center, tangent, 4 * a, a, 8, 0.0)

    def test_prescribed_fields_and_flux_sign(self):
        t = np.array([0.0, 0.0, 1.0])
        _, n, w = predict.probes(np.zeros(3), t, 0.1, 0.001, 8, 0.0)
        c = np.cross(t, n)
        # Purely normal E must drop out. The two tangential fields give
        # |E_t|² = 9, |E_c|² = 16 and outward power (4 - 6)/2 = -1 W/m².
        e = np.tile(n * 40 + 3j * t + 4 * c, (len(w), 1, 1))
        h = np.tile(t + 2j * c, (len(w), 1, 1))
        area = 2 * math.pi * 0.001 * 0.096
        got = predict.integrals(e, h, t, n, w) / area
        np.testing.assert_allclose(got, [9, 16, 1, -1], atol=1e-12, rtol=1e-12)
        h[: len(w) // 2] *= -1
        got = predict.integrals(e, h, t, n, w) / area
        np.testing.assert_allclose(got, [9, 16, 1, 0], atol=1e-12, rtol=1e-12)

    def test_ties_and_nonfinite(self):
        np.testing.assert_array_equal(predict.ranks([2, 1, 2 + 1e-13, 3]), [2, 4, 3, 1])
        with self.assertRaises(ValueError):
            predict.ranks([np.nan])

    def test_archived_rankings(self):
        path = fixtures.HERE / "evidence" / "predictions.csv"
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 93)
        for name in fixtures.NAMES:
            table = [row for row in rows if row["case"] == name]
            choices = list(range(1, len(fixtures.groups(name)) + 1))
            self.assertEqual([int(row["group"]) for row in table], choices)
            for prefix, _, _ in predict.RULES:

                def col(key):
                    return np.array([float(r[prefix + key]) for r in table])

                np.testing.assert_allclose(
                    col("axial_V2") + col("circumferential_V2"), col("tangent_V2"), rtol=1e-13
                )
                self.assertTrue(
                    (abs(col("signed_flux_W")) <= col("abs_flux_W") * (1 + 1e-12)).all()
                )
                for key, score in [("rank", "tangent_V2"), ("flux_rank", "abs_flux_W")]:
                    self.assertEqual(sorted(col(key)), choices)
                    np.testing.assert_array_equal(col(key), predict.ranks(col(score)))
