"""Synthetic checks for the fixed held-out grid and its replay."""

import json
import unittest
from itertools import product

from examples.optimize_installed import DEFAULT_MESH, REFINED_MESH
from examples.verify_installed import check_training_selection, holdout_cases, reduce_holdout


class InstallationHoldout(unittest.TestCase):
    def test_fixed_matched_grid(self):
        cases = holdout_cases()
        self.assertEqual(len({case["name"] for case in cases}), 296)
        errors = {"".join(signs): tuple(1 if sign == "+" else -1 for sign in signs)
                  for signs in product("+-", repeat=3)}
        errors["nominal"] = (0, 0, 0)
        for cut, nominal in (("isolated", (345, 320, 294)), ("mounted", (349, 320, 298)),
                             ("margin", (349, 320, 294)),
                             ("stock", (360, 340, 310)), ("either", (345, 320, 298))):
            expected = {
                (mast, frequency, key, tuple(length + delta for length, delta in zip(nominal, error)))
                for mast in (-70, 70)
                for frequency in (432_000_000, 433_500_000, 436_500_000, 438_000_000)
                for key, error in errors.items()
                if cut != "stock" or key == "nominal"
            }
            self.assertEqual({
                (case["mast_x_mm"], case["frequency_hz"], case["error"], tuple(case["lengths_mm"]))
                for case in cases if case["cut"] == cut
            }, expected)

    def test_training_selection(self):
        selection = dict(rods_only=dict(lengths_mm=[345, 320, 294]),
                         installed=dict(lengths_mm=[349, 320, 298], mast_x_mm=70),
                         either_hole=dict(lengths_mm=[345, 320, 298]),
                         with_headroom=dict(lengths_mm=[349, 320, 294], mast_x_mm=70))
        with self.assertRaisesRegex(ValueError, "rerun .* --refine"):
            check_training_selection(selection)
        with self.assertRaisesRegex(ValueError, "rerun .* --refine"):
            check_training_selection(dict(selection, mesh=DEFAULT_MESH))
        selection["mesh"] = REFINED_MESH
        check_training_selection(dict(selection=selection))
        check_training_selection(selection)
        for key in ("installed", "with_headroom"):
            with self.subTest(pick=key):
                pick = dict(selection[key], mast_x_mm=-70)
                with self.assertRaisesRegex(ValueError, f"{key} must use mast_x_mm=70"):
                    check_training_selection(dict(selection, **{key: pick}))
        for key in ("rods_only", "installed", "either_hole", "with_headroom"):
            with self.subTest(pick=key):
                wrong_cut = dict(selection[key], lengths_mm=[0, 0, 0])
                with self.assertRaisesRegex(ValueError, key):
                    check_training_selection(dict(selection, **{key: wrong_cut}))

    def test_reduce_and_check_coverage(self):
        cases = holdout_cases()
        mesh = dict(level=1, m=1, order=8, mutual_order=6)
        records = [
            dict(case, mesh=mesh, gain_0_dbi=7, gain_135_dbi=-3, swr=1.5,
                 rear_gain_dbi=-5, rear_angle_deg=180)
            for case in cases
        ]
        by_name = {record["name"]: record for record in records}
        minus = "isolated/mast_minus_70/432000000/nominal"
        plus = "isolated/mast_plus_70/438000000/+++"
        mounted = "mounted/mast_plus_70/432000000/nominal"
        rear = "isolated/mast_minus_70/432000000/---"
        by_name[minus].update(gain_0_dbi=6.4)
        by_name[plus].update(gain_135_dbi=2, swr=2.1)
        by_name[mounted].update(gain_135_dbi=0)
        by_name["mounted/mast_minus_70/432000000/nominal"].update(gain_135_dbi=3)
        by_name[rear].update(rear_gain_dbi=2, rear_angle_deg=183)

        result = reduce_holdout(json.loads(json.dumps(dict(records=records[::-1]))))
        self.assertEqual(result["mesh"], mesh)
        isolated, mounted_result = result["isolated"], result["mounted"]
        self.assertLess(isolated["mast_plus_70"]["worst_margin_db"],
                        mounted_result["mast_plus_70"]["worst_margin_db"])
        self.assertGreater(isolated["mast_minus_70"]["worst_margin_db"],
                           mounted_result["mast_minus_70"]["worst_margin_db"])
        envelope = isolated["both_holes"]
        self.assertEqual(envelope["worst_margin_db"], 5)
        self.assertEqual(envelope["limiting_case"]["name"], plus)
        self.assertEqual(envelope["min_wanted_dbi"], 6.4)
        self.assertEqual(envelope["gain_case"]["name"], minus)
        self.assertEqual(envelope["max_swr"], 2.1)
        self.assertEqual(envelope["swr_case"]["name"], plus)
        self.assertEqual(envelope["rear_case"]["name"], rear)
        self.assertEqual(envelope["rear_gain_dbi"], 2)
        self.assertEqual(envelope["rear_angle_deg"], 183)
        self.assertFalse(envelope["feasible"])
        self.assertTrue(mounted_result["both_holes"]["feasible"])
        with self.assertRaisesRegex(ValueError, "missing 1"):
            reduce_holdout(records[:-1])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            reduce_holdout(records + records[:1])
        with self.assertRaisesRegex(ValueError, "mixed mesh"):
            reduce_holdout([dict(records[0], mesh=dict(mesh, level=2)), *records[1:]])
