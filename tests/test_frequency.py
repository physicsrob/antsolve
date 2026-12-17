"""Check that the frequency diagnostic never relabels an altered native input as original."""

import csv
from decimal import Decimal
from math import isclose
import unittest

from compatibility.fortran.build import sha
from compatibility.fortran.driver import DX, prepare
from compatibility.frequency import CASES, FR, HERE, NATIVE_C, TORCH_C, source, trials


class FrequencyControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (HERE / "results.tsv").open(encoding="ascii") as f:
            saved = list(csv.DictReader(f, delimiter="\t"))
        cls.rows = {(row["name"], row["trial"]): row for row in saved}
        if len(cls.rows) != len(saved):
            raise ValueError("duplicate diagnostic")

    def test_only_fr_changes(self):
        self.assertEqual(len(self.rows), 3 * len(CASES))
        self.assertEqual(NATIVE_C, Decimal("299800000"))
        self.assertEqual(TORCH_C, Decimal("299795637.69272923"))
        for name in CASES:
            _, _, original = source(name)
            token = FR.search(original)[1].decode()
            f = Decimal(token)
            candidate = self.rows[name, "original"]["torch_untimed_sha256"]
            for trial, mhz, deck in trials(original):
                row = self.rows[name, trial]
                self.assertEqual(row["torch_untimed_sha256"], candidate)
                self.assertEqual(row["torch_MHz"], token)
                self.assertEqual(row["native_MHz"], mhz)
                self.assertEqual(sha(original), row["torch_input_sha256"])
                self.assertEqual(sha(deck), row["native_input_sha256"])
                self.assertEqual(prepare(deck, DX), (deck, None))
                self.assertEqual(FR.sub(b"FR", original), FR.sub(b"FR", deck))
                self.assertEqual(original == deck, trial == "original")
                target = {
                    "original": f,
                    "same_lambda": f * NATIVE_C / TORCH_C,
                    "reverse": f * TORCH_C / NATIVE_C,
                }[trial]
                self.assertLess(abs(Decimal(mhz) / target - 1), Decimal("1e-16"))

    def test_reject_sweeps_and_extra_records(self):
        original = source("half")[2]
        for data in (original + original, original.replace(b"FR 0 1", b"FR 0 2"), b"CE\nEN\n"):
            with self.assertRaises(ValueError):
                list(trials(data))

    def test_impedance_and_directional_control(self):
        for name in CASES:
            a, b, c = (self.rows[name, t] for t in ("same_lambda", "original", "reverse"))
            for row in (a, b, c):
                dz = complex(float(row["torch_R"]), float(row["torch_X"])) - complex(
                    float(row["native_R"]), float(row["native_X"])
                )
                self.assertTrue(isclose(abs(dz), float(row["abs_dZ_ohm"]), rel_tol=1e-9))
            for metric in ("abs_dZ_ohm", "RP_field_rel"):
                self.assertLess(float(a[metric]), float(b[metric]))
                self.assertLess(float(b[metric]), float(c[metric]))
            self.assertEqual(
                float(a["abs_dZ_ohm"]) == 0, name not in ("horizontal_g0", "funet-yagi")
            )
            self.assertGreater(float(a["RP_field_rel"]), 0)

    def test_unrotated_range_phase(self):
        for trial in ("original", "same_lambda", "reverse"):
            row = self.rows["funet-yagi", trial]
            for actor, speed in (("native", NATIVE_C), ("torch", TORCH_C)):
                cycles = Decimal("1e10") * Decimal(row[actor + "_MHz"]) / speed
                self.assertEqual(Decimal(row[actor + "_range_deg"]), round(-360 * (cycles % 1), 2))
        self.assertEqual(self.rows["funet-yagi", "original"]["native_range_deg"], "-81.17")
        self.assertEqual(self.rows["funet-yagi", "same_lambda"]["native_range_deg"], "-119.61")


if __name__ == "__main__":
    unittest.main()
