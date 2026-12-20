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

    def test_first_endpoint(self):
        first, original = doublet_check.support_report(name="support-first.csv")
        self.assertEqual(original["status"], "unresolved")
        self.assertEqual(
            {x["quantity"] for x in first if x["status"] == "unresolved"},
            {"C", "delta", "slope", "delta_F"},
        )
        unloaded = {
            row["grid"]: row for row in read(HERE / "doublet.csv") if row["exchange"] == "0"
        }
        data = read(HERE / "support-first.csv")
        for row in data:
            ref = unloaded.get(row["grid"], unloaded["fine"])
            for key in ("Z", "Fp", "Fq"):
                self.assertLess(abs(number(row, key + "0") - number(ref, key)), 1e-9)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "support.csv"
            side = next(row for row in data if row["grid"] == "farther")
            self.assertEqual(float(side["gap_m"]), 0.0525)
            side["gap_m"] = "0.052"
            save(path, data)
            with self.assertRaisesRegex(ValueError, "incorrect support fixture"):
                doublet_check.support_report(folder)
            side["gap_m"] = "0.0525"
            side["R"] = "0"
            save(path, data)
            with self.assertRaisesRegex(ValueError, "support response"):
                doublet_check.support_report(folder)

    def test_one_sided_check(self):
        resolved, decision = doublet_check.support_report()
        self.assertEqual(len(resolved), 9)
        self.assertTrue(all(r["status"] == "resolved" for r in resolved))
        self.assertEqual(decision["status"], "endpoint")
        self.assertEqual(decision["gap_m"], 0.05)
        self.assertTrue(decision["consistent"])

        data = read(HERE / "support.csv")
        rows = {row["grid"]: row for row in data}
        first = next(r for r in read(HERE / "support-first.csv") if r["grid"] == "fine")
        self.assertEqual((rows["fine"]["level"], rows["fine"]["support_angular"]), ("3", "3"))
        for grid in (
            "support_angular",
            "support_axial",
            "support_quadrature",
            "mutual",
            "farther",
            "wire_axial",
        ):
            baseline = first if grid == "wire_axial" else rows["fine"]
            for key in ("Z0", "Fp0", "Fq0"):
                self.assertLess(abs(number(rows[grid], key) - number(baseline, key)), 1e-9)

        # A side derivative that reverses the trend invalidates an
        # endpoint assessment, even though the center still resolves.
        with TemporaryDirectory() as folder:
            side = rows["farther"]
            for key in ("slope_re", "slope_im", "dR"):
                side[key] = str(-float(side[key]))
            save(Path(folder) / "support.csv", data)
            _, decision = doublet_check.support_report(folder)
            self.assertFalse(decision["consistent"])
            self.assertEqual(decision["status"], "unresolved")
