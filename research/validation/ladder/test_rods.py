"""Offline replay of the two-rod experiment and checks of its units and signs."""

import contextlib
from io import StringIO
from math import pi
from statistics import mean
from unittest import TestCase
from unittest.mock import patch

from .probe import GAP, HERE, observations
from .rod_check import SOLVERS, gap_check, modes, records, run, table, transfer_error
from .rods import HEIGHT, cuts


class Reading(TestCase):
    def test_gap_scale(self):
        gap_check()
        x, y, z = GAP["open250"]
        with patch.dict(GAP, open250=(x, y, z * 2)), self.assertRaisesRegex(ValueError, "scale"):
            gap_check()

    def test_signed_combination(self):
        self.assertEqual(modes(2j, -2j), (0j, 2j))
        self.assertEqual(modes(1j, 1j), (1j, 0j))
        key, legs, sensitivity = next(observations())
        self.assertEqual(key, ("open250", 0.25))
        common, differential = modes(*legs)
        self.assertAlmostEqual(abs(common), 6.77, places=2)
        self.assertAlmostEqual(abs(differential), 41.95, places=2)
        self.assertLess(sensitivity, 1.80)
        for c, h in HEIGHT.items():
            for beta, z in cuts(c):
                self.assertAlmostEqual(beta, 2 * pi * z)
                self.assertTrue(0 < z < h)

    def test_replay(self):
        with contextlib.redirect_stdout(StringIO()):
            run(HERE / "rods.csv")
        values, ports = records(HERE / "rods.csv")
        self.assertEqual(len(ports), 47)
        common = [r for r in table(values) if r["quantity"] == "common_mA_V"]
        self.assertEqual(len(common), 15)
        for s, reference in zip(SOLVERS, (0.88742, 0.88748, 0.86821), strict=True):
            self.assertTrue(all(r[s] < r["measured"] for r in common))
            self.assertAlmostEqual(
                mean(abs(r[s] - r["measured"]) for r in common), reference, places=5
            )
        diff = [
            transfer_error("default", k, 1, modes(*legs)[1], values, ports)
            for k, legs, _ in observations()
            if k[0] == "open250"
        ]
        self.assertAlmostEqual(mean(diff), 0.01803, places=5)
        for (s, v, c), (_, _, power, coarse) in ports.items():
            self.assertLess(abs(coarse - power), 0.00021)
            if s == "default":
                self.assertLess(abs(power - 1), 1e-10)
            elif v == "nominal":
                self.assertLess(abs(power - 1), 0.004)
            elif v == "short":
                self.assertGreater(power, 1.22)
