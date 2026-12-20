"""Protect the saved reference comparisons without recompiling or importing the solver."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from . import audit, doublet_check
from .tables import HERE, number, read, save


class Evidence(unittest.TestCase):
    def test_pair_coverage(self):
        for reserved, count in ((False, 14), (True, 21)):
            rows = audit.pair_report(reserved=reserved)
            self.assertEqual(len(rows), count)
            self.assertTrue(all(r["status"] == "resolved" for r in rows))

    def test_arm_exchange(self):
        result = doublet_check.bare_report()
        self.assertEqual(len(result), 18)
        self.assertTrue(all(r["status"] == "resolved" for r in result))
        old = read(HERE.parents[1] / "bends" / "evidence" / "common.csv")
        for row in read(HERE / "doublet.csv"):
            shift = int(row["exchange"])
            archived = next(
                r
                for r in old
                if (r["level"], r["m"], float(r["exchange_m"]))
                == (row["level"], row["angular"], abs(shift))
            )
            prefix = "reversed_" if shift < 0 else ""
            for key, a, b, tol in (
                ("Z", "r_ohm", "x_ohm", 2e-6),
                ("C", "cm8_real_a", "cm8_imag_a", 1e-11),
                ("D", "dm8_real_a", "dm8_imag_a", 1e-11),
            ):
                expected = complex(float(archived[prefix + a]), float(archived[prefix + b]))
                self.assertLess(abs(number(row, key) - expected), tol)

    def test_reject_corruption(self):
        data = read(HERE / "doublet.csv")
        with TemporaryDirectory() as folder:
            path = Path(folder) / "doublet.csv"
            save(path, data[1:])
            with self.assertRaisesRegex(ValueError, "missing"):
                doublet_check.bare_report(folder)
            data[0]["Iplus_im"] = "0.01"
            save(path, data)
            with self.assertRaisesRegex(ValueError, "ring currents"):
                doublet_check.bare_report(folder)
            data = read(HERE / "pair-reserved.csv")
            next(row for row in data if row["drive"] == "mixed")["dI1_im"] = "0.02"
            save(Path(folder) / "pair-reserved.csv", data)
            with self.assertRaisesRegex(ValueError, "mixed response"):
                audit.pair_report(folder, reserved=True)
