"""Joins, conventions and audit trail of the updated measurement table."""

import unittest

from . import compare


class Cases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.observations = compare.read("expanded/comparisons.csv")
        cls.loops = [r for r in compare.read("roundloops/solves.csv") if r["variant"] == "main"]

    def group(self, source, quantity=None):
        return [
            r
            for r in self.observations
            if r["source"] == source and (quantity is None or r["quantity"] == quantity)
        ]

    def test_reuse_dot_coordinates_and_exclude_omission_control(self):
        data = self.group(compare.LOOP)[:5]
        revised = [compare.roundloop(r, self.loops) for r in data]
        for old, new in zip(data, revised, strict=True):
            self.assertEqual(old["default_re"], "")
            self.assertFalse(new["default_im"])
            self.assertIn("control:", new["nec2_and_ek_model"])
            for key in old:
                if not key.startswith("default_"):
                    self.assertEqual(old[key], new[key])
        all_three = compare.errors(revised, ("nec2", "opennec", "default"))
        for result, expected in zip(all_three, (5.027688, 1.345802, 0.822240), strict=True):
            self.assertAlmostEqual(result, expected, places=5)
        with self.assertRaises(ValueError):
            compare.roundloop(data[0], self.loops + self.loops)
        with self.assertRaises(ValueError):
            compare.roundloop(data[0], [])

    def test_shifts_use_round_empty_resonance(self):
        rows = self.group(compare.BLOCK, "Resonance shift")
        for row, expected in zip(rows, (-2.52048, -9.59149), strict=True):
            actual = compare.roundloop(row, self.loops)
            self.assertAlmostEqual(float(actual["default_re"]), expected, places=4)

    def test_image_convention_and_measured_frequency(self):
        rods = compare.unique(compare.read("square/predictions.csv"), lambda r: int(r["height_mm"]))
        rows = [compare.screen(r, rods) for r in self.group(compare.ROD)]
        self.assertAlmostEqual(float(rows[0]["default_re"]), 63.83405, places=5)
        self.assertAlmostEqual(compare.errors(rows, ("default",))[0], 2.096, places=3)
        rods[74]["MHz"] = "880"
        with self.assertRaises(ValueError):
            compare.screen(rows[0], rods)

    def test_signed_liquid_difference(self):
        first = self.group(compare.TANK, "Liquid substitution")[0]
        sols = {(835, "body"): 40 + 1j, (835, "head"): 50 - 4j}
        row = compare.tank(first, sols)
        self.assertEqual(float(row["default_re"]), -10)
        self.assertEqual(float(row["default_im"]), 5)
        z = complex(float(first["measured_re"]), float(first["measured_im"]))
        self.assertAlmostEqual(float(row["default_abs_difference"]), abs(-10 + 5j - z))

    def test_box_keeps_both_published_references_but_only_one_measured_case(self):
        old, another = self.group(compare.BOX)[:2]
        values = {
            ("center", 1060): dict(
                case="finite", G_mS="5", B_mS="-7", raised_G_mS="6", raised_B_mS="8"
            )
        }
        a, b = (compare.bonded(r, values) for r in (old, another))
        self.assertNotEqual(a["published_model"], b["published_model"])
        self.assertEqual((float(a["default_re"]), float(a["default_im"])), (5, -7))
        self.assertEqual(a["default_abs_difference"], b["default_abs_difference"])


if __name__ == "__main__":
    unittest.main()
