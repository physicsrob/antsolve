"""Replay controls for the supplemental proposal. No numerical modules required."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from .narrow_check import CENTRE, FINE, SIDES, VARIATIONS, narrow_report
from .tables import columns, save


def rows():
    for key in ("fine", *SIDES, *VARIATIONS):
        h = SIDES.get(key, CENTRE)
        r = 0.05 - 8 * (h - CENTRE)
        work = 0.5 / (1 + r)
        yield dict(
            grid=key,
            gap_m=h,
            **(FINE | VARIATIONS.get(key, {})),
            **columns(
                Z0=1,
                Z=1 + r,
                delta=r,
                slope=-8,
                Iplus=1,
                Iminus=-1,
                C=0,
                D=1,
                Fp=1,
                Fq=1j,
                Fp0=0,
                Fq0=0,
            ),
            R=r,
            dR=-8,
            reaction_error=0,
            residual=0,
            accepted_w=work,
            radiated_w=work,
        )


class Replay(unittest.TestCase):
    def check(self, records):
        with TemporaryDirectory() as root:
            save(Path(root) / "narrow.csv", records)
            return narrow_report(root)

    def test_fixed_gap_and_resolution(self):
        data = list(rows())
        records, result = self.check(data)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(len(records), 9)
        data[0]["gap_m"] += 0.0001
        with self.assertRaisesRegex(ValueError, "fixture"):
            self.check(data)
        data = list(rows())
        data[-1]["support_axial"] = 32
        with self.assertRaisesRegex(ValueError, "resolution"):
            self.check(data)

    def test_inconsistent_derivative_and_weak_field(self):
        data = list(rows())
        side = next(r for r in data if r["grid"] == "farther")
        side["slope_re"] = 8
        with self.assertRaisesRegex(ValueError, "derivative"):
            self.check(data)
        side["dR"] = 8
        _, result = self.check(data)
        self.assertEqual(result["status"], "unresolved")
        data = list(rows())
        data[-1]["Fp0_re"] = 0.02
        changes, result = self.check(data)
        self.assertEqual(result["status"], "unresolved")
        self.assertEqual([x["quantity"] for x in changes if x["status"] != "resolved"], ["delta_F"])
