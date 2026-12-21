"""Ensure the comparison uses signed complex differences and fixed peak voltage."""

from math import sqrt
import unittest

from . import check


def example():
    row = dict(
        refinement="fine",
        feed_W=0.1,
        radiated_W=0.098,
        heat_W=0.002,
        imbalance=0,
        extinction_W=0.003,
        scattered_W=0.001,
        residual=1e-11,
        reaction_error_ohm=1e-11,
    )
    for key, z in dict(air_Z=4 - 1j, dZ=1 + 1j, dP=0, dQ=0, dy_Z=0).items():
        row[key + "_re"], row[key + "_im"] = z.real, z.imag
    return row


class TestMetrics(unittest.TestCase):
    def test_differences(self):
        row = example()
        moved = row | {"dP_re": 1e-8, "dQ_im": -1e-8, "dy_Z_im": 0.001}
        scores = check.compare(moved, row)
        self.assertAlmostEqual(scores["dF"], sqrt(2))
        self.assertAlmostEqual(scores["dy_Z"], 1.0)
        self.assertEqual(scores["heat"], 0.0)
        with self.assertRaises(ValueError):
            check.compare(row | {"dP_re": float("nan")}, row)

    def test_accounting(self):
        row = example()
        check.validate(row)
        for change in ({"dZ_im": 0}, {"scattered_W": 0}, {"radiated_W": 0.1}, {"imbalance": 0.05}):
            with self.assertRaises(ValueError):
                check.validate(row | change)

    def test_axes(self):
        full = {k: 8 for fields in check.AXES.values() for k in fields}
        rows = {"fine": full}
        for tag, keys in check.AXES.items():
            rows[tag] = full | {keys[0]: 6}
        check.verify_axes(rows)
        rows["voxel"]["wire_level"] = 4
        with self.assertRaises(ValueError):
            check.verify_axes(rows)


if __name__ == "__main__":
    unittest.main()
