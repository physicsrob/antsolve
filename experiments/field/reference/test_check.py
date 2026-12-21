"""Replay decisions including missing data, small differences and omitted power."""

from math import sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from experiments.assembly.wirecheck.tables import columns, save
from . import check


def synthetic(lifted=False):
    for medium in ("soil",) if lifted else ("free", "soil"):
        soil = medium == "soil"
        for grid in check.SOIL if soil else check.COMMON:
            for supported in (0, 1):
                z = (2 if soil else 1) + 0.001 * supported
                p = 0.5 / z
                f = 0.2 + 0.002 * supported
                yield dict(
                    grid=grid,
                    medium=medium,
                    support=supported,
                    lift_m=1.25 if lifted else 0.0,
                    level=2 if grid == "wire_axial" else 3,
                    angular=1 if grid == "wire_angular" else 2,
                    order=8 if grid == "wire_quadrature" else 10,
                    support_axial=supported * (40 if grid == "support_axial" else 64),
                    support_angular=supported * (2 if grid == "support_angular" else 3),
                    **columns(
                        Z=z,
                        height=0.1 if soil else 0.0,
                        slope=0.2 * supported,
                        Fp=f,
                        Fq=1j,
                        Fp1=f / sqrt(p),
                        Fq1=1j / sqrt(p),
                    ),
                    accepted_w=p,
                    sky_w=p * 0.5,
                    prop_w=p * (0.3 if soil else 0.5),
                    evan_w=p * (0.2 if soil else 0),
                    residual=0,
                    reaction_error=0,
                )


class Decisions(unittest.TestCase):
    def replay(self, rows, lifted=False):
        with TemporaryDirectory() as directory:
            save(Path(directory) / ("lifted.csv" if lifted else "nominal.csv"), rows)
            return check.reference_report(directory, lifted=lifted)

    def test_parts(self):
        for lifted, count in ((False, 42), (True, 20)):
            rows = self.replay(list(synthetic(lifted)), lifted)
            self.assertEqual(len(rows), count)
            self.assertTrue(all(r["status"] == "resolved" for r in rows))
            for r in rows:
                self.assertAlmostEqual(r["omission_pct"], 20 if r["medium"] == "soil" else 0.0)

    def test_small_change_gets_its_own_floor(self):
        rows = list(synthetic())
        r = rows[-1]
        r["Z_re"] += 0.00008
        work = 0.5 / r["Z_re"]
        scale = work / r["accepted_w"]
        for k in ("accepted_w", "sky_w", "prop_w", "evan_w"):
            r[k] *= scale
        for k in ("Fp1_re", "Fq1_im"):
            r[k] /= sqrt(scale)
        failed = [row["quantity"] for row in self.replay(rows) if row["status"] != "resolved"]
        self.assertEqual(failed, ["delta"])

    def test_missing_height_and_power(self):
        rows = list(synthetic(True))
        with self.assertRaisesRegex(ValueError, "missing"):
            self.replay(rows[:-1], True)
        rows[0]["lift_m"] = 1.0
        with self.assertRaisesRegex(ValueError, "translation"):
            self.replay(rows, True)
        rows[0]["lift_m"] = 1.25
        rows[0]["evan_w"] = 0.0
        self.assertTrue(any(r["status"] != "resolved" for r in self.replay(rows, True)))
