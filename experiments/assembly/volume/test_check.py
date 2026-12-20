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

    def test_validate_inputs_and_power(self):
        row = example() | {"case": "nominal", "refinement": "fine", "imbalance": 0, "residual": 0}
        for body, xyz, eps in zip("AB", check.CENTERS["nominal"], check.EPS, strict=True):
            row.update({f"{body}_{axis}_m": x for axis, x in zip("xyz", xyz, strict=True)})
            row[body + "_eps_re"], row[body + "_eps_im"] = eps.real, eps.imag
        row["feed_W"] = (0.5 / (3 + 2j)).real
        row["radiated_W"] = row["feed_W"] - row["heat_A_W"] - row["heat_B_W"]
        check.validate(row)
        for changes in (
            {"B_x_m": 0.01},
            {"A_eps_im": 0.2},
            {"radiated_W": 0.002},
            {"heat_A_W": -1e-5},
            {"dZ_im": 0.02},
            {"imbalance": 1e-4},
        ):
            with self.assertRaises(ValueError):
                check.validate(row | changes)


if __name__ == "__main__":
    unittest.main()
