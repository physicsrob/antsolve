"""Check the analytic profile and the facing-angle convention on both wires."""

import csv
from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

from . import tem


def evidence():
    with Path(__file__).with_name("evidence").joinpath("tem.csv").open() as f:
        return [{name: float(value) for name, value in r.items()} for r in csv.DictReader(f)]


class TemTests(unittest.TestCase):
    def test_fourier_series_against_bipolar_density(self):
        theta = 2 * np.pi * np.arange(128) / 128
        half = 0.025
        a = 0.001
        density = np.sqrt(half**2 - a**2) / (half - a * np.cos(theta))
        self.assertAlmostEqual(density.mean(), 1.0)
        for m, c in enumerate(tem.reference(a, 2 * half), start=1):
            self.assertLess(abs(2 * np.mean(density * np.exp(1j * m * theta)) - c), 1e-14)

    def test_both_wires_in_common_coordinates(self):
        data = evidence()
        self.assertEqual(len(data), 30)
        for a, b in zip(data[::2], data[1::2], strict=True):
            self.assertEqual((a["level"], a["z_m"], a["y_mm"]), (b["level"], b["z_m"], -25))
            self.assertEqual(b["y_mm"], 25)
            for key in a:
                if key.startswith(("iz", "s1", "s2")):
                    self.assertAlmostEqual(a[key], -b[key], delta=1e-10)
                if key.startswith(("c1", "c2")):
                    self.assertAlmostEqual(a[key], b[key], delta=1e-10)
            if a["level"] == 3:
                if a["z_m"] in (4, 8, 12):
                    for j, target in enumerate(tem.reference(0.001, 0.05), start=1):
                        coeff = complex(a[f"c{j}_real"], a[f"c{j}_imag"])
                        self.assertLess(abs(coeff / target - 1), 0.0004)
                if a["z_m"] == 14.98:
                    self.assertGreater(b["s1_real"], 0.06)
                    self.assertLess(b["c2_real"], 0)
                if a["z_m"] == 1.01:
                    self.assertGreater(a["c1_real"], 0.13)

    @unittest.skipUnless(find_spec("scipy"), "surface solve requires SciPy")
    def test_coarse_solve(self):
        for row, saved in zip(tem.rows(1), evidence()[:10], strict=True):
            for key, value in row.items():
                self.assertAlmostEqual(value, saved[key], delta=1e-10)
