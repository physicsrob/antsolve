"""Synthetic numeric fields for the independent registration tools."""

from decimal import Decimal
import unittest

from compatibility.acceptance.reserve_cards import Inapplicable, fingerprints, serialize
from compatibility.models.corpus import records

SIMPLE = b"""CM Private source note
CE
GW 1 3 0 0 -0.05 0 0 0.05 .000125
GE
EX 0 1 2 0 1
RP 0 2 1 0 0 0 15
EN
"""


class Serialization(unittest.TestCase):
    def test_numeric_fields_and_explicit_zeros(self):
        rows = records(SIMPLE)
        free, _ = serialize(rows, "free")
        self.assertNotIn(b"Private", free)
        self.assertIn(b"GW 1 3 0. 0. -0.05 0. 0. 0.05 0.000125\n", free)
        self.assertEqual(records(free), rows)
        fixed, _ = serialize(rows, "fixed")
        for line in fixed.splitlines()[1:]:
            self.assertEqual(len(line), 80)
        self.assertTrue(fixed.splitlines()[1].startswith(b"GW  1    3"))
        self.assertEqual(fixed.splitlines()[1][-10:], b"  0.000125")

    def test_signed_zero_and_exact_compact_exponents(self):
        rows = records(SIMPLE.replace(b"-0.05", b"-0.").replace(b".000125", b"1.23456e-17"))
        fixed, _ = serialize(rows, "fixed")
        line = fixed.splitlines()[1]
        self.assertEqual(line[30:40], b"       -0.")
        self.assertEqual(line[-10:], b".123456-16")
        free, _ = serialize(rows, "free")
        self.assertTrue(records(free)[0][5].is_signed())
        self.assertEqual(records(free)[0][-1], Decimal("1.23456e-17"))

    def test_free_compacts_before_rejecting_oversize_records(self):
        rows = records(b"GW 8 31 " + b"0.000000000006 " * 7 + b"\nGE\nEN\n")
        data, _ = serialize(rows, "free")
        self.assertEqual(records(data), rows)
        self.assertLessEqual(max(map(len, data.splitlines())), 80)
        for value in (b"12345678901.12345678901", b"1.23456789123456789e-18"):
            with self.subTest(value=value), self.assertRaises(Inapplicable):
                serialize(records(SIMPLE.replace(b".000125", value)), "free")

    def test_rejects_rounding_and_truncation(self):
        for replacement, value in (
            (b".000125", b"0.123456789123"),
            (b"GW 1", b"GW 1000"),
            (b"GW 1", b"GW 1.01"),
        ):
            with self.subTest(value=value), self.assertRaises(Inapplicable):
                serialize(records(SIMPLE.replace(replacement, value)), "fixed")
        with self.assertRaises(Inapplicable):
            serialize([("CE",), ("EN",)], "fixed")

    def test_host_conversion_does_not_reorder_any_calculation_card(self):
        rows = records(SIMPLE.replace(b"EN", b"ZO 50\nFR 0 2 0 0 100 5\nEN"))
        plain = [r for r in rows if r[0] != "ZO"]
        free, recipe = serialize(rows, "free")
        self.assertIn("ZO", recipe)
        self.assertEqual(records(free), plain)
        self.assertEqual(fingerprints(rows), fingerprints(plain))
        self.assertEqual(fingerprints(rows)["geometry"], fingerprints(records(SIMPLE))["geometry"])
        self.assertNotEqual(fingerprints(rows)["records"], fingerprints(records(SIMPLE))["records"])
        with self.assertRaises(Inapplicable):
            serialize(records(SIMPLE.replace(b"EN", b"ZO 50 1\nEN")), "free")
