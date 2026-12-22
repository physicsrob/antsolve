"""Replay the archive without loading a numerical library or launching a solve."""

import unittest

from .cuts import Z
from .site_check import (
    HERE,
    channels,
    comparisons,
    controls,
    monitor_average,
    profiles,
    read,
    subtract,
)


class ArchivedSite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read(HERE / "profiles.csv")
        cls.data = profiles(cls.rows)
        cls.transfer = read(HERE / "transfer.csv")

    def test_archive(self):
        self.assertEqual(len(self.data), 37)
        controls(self.data, self.transfer)
        # Each method, mesh and load is compared on its own complex cuts.
        samples = dict(comparisons(self.data))
        self.assertEqual(len(samples), 79)
        misses = [key for key, (error, target, _) in samples.items() if target and error > target]
        self.assertEqual(misses, [])
        for arm, expected in (("equal", 0.11949), ("offset", 0.05738)):
            value, _, _ = samples[arm, "fine", "line", "delta_C"]
            self.assertAlmostEqual(100 * value, expected, places=5)

    def test_local_resolution(self):
        def worst(arm, x, y):
            a, b = (channels(self.data, method + "_" + arm)["delta_C"] for method in (x, y))
            return max(abs(u / v - 1) for u, v in zip(a, b, strict=True))

        for arm in ("equal", "offset"):
            self.assertGreater(worst(arm, "fine", "line"), 0.02)
            self.assertLess(worst(arm, "edge", "local"), worst(arm, "guide", "line"))

    def test_phasors_before_magnitudes(self):
        modes = channels(self.data, "fine_offset")
        self.assertEqual(modes["delta_C"], subtract(modes["C"], modes["C0"]))
        self.assertGreater(abs(modes["delta_C"][12].real), 1e-6)
        self.assertLess(modes["delta_C"][12].imag, -3e-6)
        self.assertGreater(abs(modes["C0"][12]), 400e-6)

    def test_reciprocal_average(self):
        # Two different quadratics meeting at the central seam.
        profile = [2 + 1j * abs(z - 8) + (z - 8) ** 2 * (1 if z < 8 else 5) for z in Z]
        self.assertAlmostEqual(monitor_average(profile), 2 + 1j * 1.26 / 2 + 1.26**2)

    def test_reject_missing_flipped_or_impossible(self):
        with self.assertRaises(ValueError):
            profiles(self.rows[:-1])
        with self.assertRaises(ValueError):
            profiles(self.rows + self.rows[:1])
        for name, value in (("plus_3_A", "nan"), ("copper_W", "-1e-8"), ("sky_W", "1")):
            with self.assertRaises(ValueError):
                profiles([dict(self.rows[0], **{name: value}), *self.rows[1:]])
        swapped = [dict(row) for row in self.transfer]
        swapped[-1]["reverse_A"] = str(-complex(swapped[-1]["reverse_A"]))
        with self.assertRaises(ValueError):
            controls(self.data, swapped)


if __name__ == "__main__":
    unittest.main()
