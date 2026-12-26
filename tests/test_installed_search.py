"""Synthetic training replay for the discrete installed beam search."""

import json
import unittest
from contextlib import redirect_stderr
from io import StringIO
from unittest.mock import patch

from examples import optimize_installed, verify_installed
from examples.optimize_installed import (
    CANDIDATES_MM, DEFAULT_MESH, FREQUENCIES_HZ, REFINED_MESH, STOCK_MM,
    reduce_training, training_cases,
)


class InstalledSearch(unittest.TestCase):
    def test_empty_selection(self):
        for driver, option, extra in (
            (verify_installed, "--case", []),
            (verify_installed, "--replay", ["--training-selection", "selection.json"]),
            (verify_installed, "--training-selection", []),
            (optimize_installed, "--case", []),
            (optimize_installed, "--replay", []),
        ):
            with self.subTest(driver=driver.__name__, option=option):
                stderr = StringIO()
                with patch.object(driver, "evaluate_case") as evaluate_case, redirect_stderr(stderr):
                    with self.assertRaises(SystemExit) as error:
                        driver.main([option, "", *extra])
                self.assertEqual(error.exception.code, 2)
                error_line = stderr.getvalue().splitlines()[-1]
                self.assertIn(option, error_line)
                evaluate_case.assert_not_called()

    def test_grid(self):
        self.assertEqual(len(CANDIDATES_MM), 48)
        self.assertEqual(CANDIDATES_MM[0], (345, 320, 286))
        self.assertEqual(CANDIDATES_MM[-1], (357, 328, 298))
        self.assertEqual(len(training_cases()), 441)

    def test_selection_and_installed_reversal(self):
        first, second, low_gain, high_swr = CANDIDATES_MM[:4]
        records = []
        for case in training_cases():
            lengths = case["lengths_mm"]
            mast = case["mast_x_mm"]
            edge = case["frequency_hz"] == FREQUENCIES_HZ[-1]
            scores = {first: (10, 9, 8), second: (9, 12, 7)}
            margin = scores.get(lengths, (30, 6, 6))[(None, -70, 70).index(mast)]
            if not edge:
                margin += 4
            wanted = 6.4 if edge and mast != -70 and lengths == low_gain else 6.5
            swr = 2.01 if edge and mast != 70 and lengths == high_swr else 2.0
            if lengths == first:
                swr = 1.8
            elif lengths not in (second, low_gain, high_swr, STOCK_MM):
                swr = 3.0
            records.append(dict(case, gain_0_dbi=wanted, gain_135_dbi=wanted - margin,
                                swr=swr, mesh=DEFAULT_MESH))

        result = reduce_training(json.loads(json.dumps(dict(records=records[::-1]))))
        self.assertEqual(result["mesh"], DEFAULT_MESH)
        self.assertEqual(result["with_headroom"]["lengths_mm"], first)
        self.assertEqual(result["with_headroom"]["mast_x_mm"], -70)
        self.assertEqual(result["either_with_headroom"]["lengths_mm"], first)
        self.assertEqual(result["rods_only"]["lengths_mm"], first)
        self.assertEqual(result["mast_plus_70"]["lengths_mm"], first)
        self.assertEqual(result["installed"], result["mast_minus_70"])
        self.assertEqual(result["installed"]["mast_x_mm"], -70)
        self.assertEqual(result["installed"]["lengths_mm"], second)
        self.assertEqual(result["installed"]["cuts_mm"], (15, 20, 20))
        self.assertEqual(result["installed"]["worst_margin_db"], 12)
        either = result["either_hole"]
        self.assertEqual(either["lengths_mm"], first)
        self.assertEqual(either["worst_margin_db"], 8)
        self.assertEqual(either["limiting_case"], dict(
            lengths_mm=first, mast_x_mm=70, frequency_hz=FREQUENCIES_HZ[-1],
        ))
        self.assertEqual([row["lengths_mm"] for row in result["baseline"]], [STOCK_MM] * 3)

        for record in records:
            if record["mast_x_mm"] == 70:
                record["swr"] = 3.0
        result = reduce_training(records)
        self.assertEqual(result["installed"]["lengths_mm"], second)
        self.assertIsNone(result["either_hole"])
        self.assertIsNone(result["either_with_headroom"])
        with self.assertRaisesRegex(ValueError, "missing 1"):
            reduce_training(records[:-1])

    def test_rejects_malformed_replay(self):
        records = [dict(case, mesh=REFINED_MESH, gain_0_dbi=7, gain_135_dbi=-1, swr=1)
                   for case in training_cases()]
        self.assertIsNotNone(reduce_training(records)["either_hole"])
        for update, message in (
            ({"mesh": DEFAULT_MESH}, "mixed meshes"),
            ({"mesh": {}}, "invalid mesh"),
            ({"swr": 0.99}, "invalid SWR"),
            ({"swr": float("inf")}, "invalid SWR"),
            ({"gain_0_dbi": float("nan")}, "invalid gain"),
            ({"frequency_hz": []}, "malformed training case"),
        ):
            with self.subTest(update=update), self.assertRaisesRegex(ValueError, message):
                reduce_training([records[0], dict(records[1], **update), *records[2:]])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            reduce_training([*records, records[0]])
