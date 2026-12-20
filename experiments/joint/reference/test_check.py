"""The near-zero thresholds and polarization norms must work without NumPy."""

import unittest

from .check import FLOORS, METRICS, compare


def zero():
    keys = [k for names, _, _ in METRICS.values() for k in names if k != "heat_W"]
    row = {k + part: 0.0 for k in keys for part in ("_re", "_im")}
    row["heat_W"] = 0.0
    return row


class ComparisonTest(unittest.TestCase):
    def test_minimum_denominators(self):
        trial = zero()
        for name, (keys, _, _) in METRICS.items():
            key = keys[0]
            trial[key if key == "heat_W" else key + "_im"] = 0.01 * FLOORS[name]
        for percent in compare(trial, zero()).values():
            self.assertAlmostEqual(percent, 1.0)

    def test_both_components_and_phase(self):
        reference = dict(zero(), dP_re=3.0, dQ_im=-4.0)
        trial = dict(reference, dP_im=-0.04, dQ_re=0.03)
        self.assertAlmostEqual(compare(trial, reference)["dF"], 1.0)
        conjugated = dict(reference, dQ_im=4.0)
        self.assertAlmostEqual(compare(conjugated, reference)["dF"], 160.0)

    def test_nonfinite_discrepancy(self):
        with self.assertRaises(ValueError):
            compare(dict(zero(), dZ_im=float("nan")), zero())


if __name__ == "__main__":
    unittest.main()
