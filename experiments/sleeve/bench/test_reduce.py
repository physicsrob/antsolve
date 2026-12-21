"""Synthetic checks of timing, sign, complex subtraction and uncertainty."""

import csv
import io
import unittest
from pathlib import Path

from ..site import check
from . import readings
from .reduce import contrasts


def synthetic():
    lines = ["mount,stock,wall,R_ohm,X_ohm,u_ohm"]
    for mount, stock in enumerate("BJJBBJJB", 1):
        for i, wall in enumerate([0, 1, 1, 0]):
            # Linear drift within mounts. One jacketed wall shift differs by 4 Ω.
            jacket = stock == "J"
            r = 10 + 2 * i + jacket * 7 + wall * (-2 + jacket + 4 * (mount == 2))
            x = 4 * jacket + wall * (2 - 3 * jacket)
            lines.append(f"{mount},{stock},{wall},{r},{x},0.125")
    return lines


class Reduction(unittest.TestCase):
    def test_reference_plane_and_equal_drive(self):
        records = {(stock, model): r for stock, model, r in readings.readings()}
        for model in ("guide", "surface", "cells_7", "fine"):
            a, b = (records[stock, model] for stock in ("copper_bare", "copper"))
            for key in ("impedance", "current", "power"):
                self.assertLess(abs(b[key]), abs(a[key]))
            for key in ("admittance", "reflection", "voltage"):
                self.assertGreater(abs(b[key]), abs(a[key]))
            self.assertLess(b["magnitude_change"], 0)
            self.assertGreater(abs(b["reflection"]), 8 * abs(b["magnitude_change"]))
        # A 0.1 nW error disappears in the full power budget. It is
        # appreciable compared with the change in power from the panel.
        row = check.read(check.HERE, "copper")
        wrong = row | {"metal_W": row["metal_W"] + 1e-10}
        check.validate("copper", wrong)
        with self.assertRaisesRegex(ValueError, "incremental power"):
            readings.compare(wrong, cells=False)

    def test_template_with_simulated_copper_readings(self):
        # Test the complete measurement order against the four unrounded
        # input impedances. A blank worksheet must never count as data.
        template = Path(__file__).with_name("template.csv").read_text()
        with self.assertRaises(ValueError):
            list(contrasts(io.StringIO(template)))
        bare = check.read(check.HERE, "copper_bare")
        jacketed = check.read(check.HERE, "copper")
        rows = csv.reader(io.StringIO(template))
        simulated = io.StringIO()
        writer = csv.writer(simulated)
        writer.writerow(next(rows))
        for mount, stock, wall, r, x, u in rows:
            self.assertEqual((r, x, u), ("", "", ""))
            model = bare if stock == "B" else jacketed
            z = check.number(model, "base_Z" if wall == "0" else "Z")
            writer.writerow([mount, stock, wall, z.real, z.imag, 0.01])
        simulated.seek(0)
        expected = check.contrasts(jacketed, bare)
        for (name, value, radius), z in zip(contrasts(simulated), expected, strict=True):
            self.assertLess(abs(value - z), 1e-10)
            self.assertAlmostEqual(radius, 0.04 if name == "D" else 0.02)

    def test_paired(self):
        self.assertEqual(
            list(contrasts(io.StringIO("\n".join(synthetic())))),
            [("K", 7 + 4j, 0.25), ("W_B", -2 + 2j, 0.25), ("W_J", -1j, 3.25), ("D", 2 - 3j, 3.5)],
        )

    def test_bad_record(self):
        lines = synthetic()
        for record in ("1,B,1,0,0,1", "1,B,0,0,nan,1", "1,B,0,0,0,-1", None):
            bad = lines[:1] + ([record] if record else []) + lines[2:]
            with self.assertRaises(ValueError):
                list(contrasts(io.StringIO("\n".join(bad))))
