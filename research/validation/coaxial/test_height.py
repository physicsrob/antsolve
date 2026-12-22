"""Test the cylinder height search and the recorded trials without a solver."""

import unittest

from .height import COLUMNS, replay, search


def readings(reactance=lambda h: 120 - h):
    records = []

    def sample(h, role, level):
        x = reactance(h)
        fields = ("disk", 2, h, level, role, 50, x, 1e-8, -1e-6)
        records.append(dict(zip(COLUMNS, map(str, fields), strict=True)))
        return x

    crossings = list(search(sample))
    return records, crossings


def checked(records):
    return replay(records, "disk", (2,))


class CylinderHeights(unittest.TestCase):
    def test_zero_on_a_scan_point_and_independent_finer_check(self):
        records, ((h, x, left, right),) = readings()
        self.assertEqual(len(records), 23 + 12 + 1 + 2)
        self.assertEqual([int(r["height_deg"]) for r in records[:23]], list(range(66, 199, 6)))
        self.assertEqual(h, 120 + 3 / 4096)
        self.assertEqual(x, 120 - h)
        self.assertAlmostEqual(left - right, 0.2)
        self.assertEqual(checked(records), {2: h})

    def test_upward_crossing_does_not_count(self):
        records, crossings = readings(lambda h: h - 120)
        self.assertFalse(crossings)
        with self.assertRaisesRegex(ValueError, "0 crossings"):
            checked(records)

    def test_multiple_crossings_are_never_ranked_by_closeness(self):
        records, crossings = readings(lambda h: (93 - h) * (129 - h) * (160 - h))
        self.assertEqual(len(crossings), 2)
        with self.assertRaisesRegex(ValueError, "2 crossings"):
            checked(records)

    def test_missing_reordered_mixed_or_extra_records(self):
        records, _ = readings()
        damaged = [
            records[:-1],
            records[:5] + records[6:],
            records[:2][::-1] + records[2:],
            records + records[:1],
            [dict(records[0], ground="plane")] + records[1:],
            records[:-1] + [dict(records[-1], level="1")],
        ]
        for data in damaged:
            with self.subTest(size=len(data)), self.assertRaises(ValueError):
                checked(data)

    def test_every_station_needs_a_finite_solve_and_positive_resistance(self):
        records, _ = readings()
        for key, value in [
            ("R_ohm", 0),
            ("R_ohm", "inf"),
            ("X_ohm", "nan"),
            ("residual", 1e-4),
            ("residual", -1e-12),
            ("power_defect", -1e-3),
        ]:
            damaged = dict(records[0], **{key: str(value)})
            with (
                self.subTest(key=key, value=value),
                self.assertRaisesRegex(ValueError, "unresolved"),
            ):
                checked([damaged, *records[1:]])

    def test_refined_crossing_must_be_bracketed(self):
        records, _ = readings()
        records[-1]["X_ohm"] = "0.01"
        with self.assertRaisesRegex(ValueError, "level 2 failed to bracket"):
            checked(records)
