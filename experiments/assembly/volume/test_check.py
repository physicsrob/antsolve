"""Check comparison units and complex vector handling without numerical dependencies."""

import unittest
from math import sqrt

from . import check


def example():
    row = {"heat_A_W": 1.0e-5, "heat_B_W": 2.0e-5}
    for keys, _, _ in check.METRICS.values():
        for key in keys:
            if not key.endswith("_W"):
                row[key + "_re"] = row[key + "_im"] = 0
    for key, value in {"air_Z": 2j, "dZ": 3, "A_Z": 2 + 2j, "B_Z": 1j, "omit_Z": 3 + 1j}.items():
        row[key + "_re"], row[key + "_im"] = value.real, value.imag
    return row


class TestMetrics(unittest.TestCase):
    def test_combinations(self):
        row = example()
        values = check.metrics(row)
        self.assertEqual(values["B_only"], (-1j,))
        self.assertEqual(values["B_added"], (1,))
        self.assertEqual(values["interaction"], (1 + 1j,))
        self.assertEqual(check.direct(row), 1j)

    def test_limits(self):
        row = example()
        delta = check.compare(row | {"dP_re": 1e-7, "dQ_im": -1e-7}, row)
        self.assertAlmostEqual(delta["dF"], sqrt(2))
        self.assertEqual(delta["dx_B_F"], 0)
        with self.assertRaises(ValueError):
            check.compare(row | {"heat_A_W": float("nan")}, row)


if __name__ == "__main__":
    unittest.main()
