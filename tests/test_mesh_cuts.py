"""Dipole cuts, outward normals and bookkeeping in the nested box check."""

import csv
from math import pi
import unittest

import numpy as np

from compatibility.validation.mesh.cuts import INNER, OUTER, strips
from compatibility.validation.mesh.fixtures import HERE
from compatibility.validation.mesh.regions import samples


class DipoleCuts(unittest.TestCase):
    def test_air_shell(self):
        # A divergence-free vector field. The odd part of the radial flux
        # cancels between arms. The holes remove negative flux on the z faces.
        def flux(grid):
            points, areas = grid
            x, y, z = points.T
            field = np.column_stack((x * (1 + z), y * (1 + z), -2 * z - z**2))
            return np.sum(field * areas)

        radius = 0.001
        boxes = []
        for w in (INNER, OUTER):
            power = flux(samples("half", False, 16, half_side=w))
            self.assertAlmostEqual(power, 4 * pi * radius**2 * w, delta=1e-16)
            boxes.append(power)
        self.assertAlmostEqual(flux(strips(16)), boxes[1] - boxes[0], delta=1e-16)

    def test_box_must_cross_both_undriven_arms(self):
        for name, width in (("bend", OUTER), ("half", 0.01), ("half", 0.25)):
            with self.assertRaises(ValueError):
                samples(name, False, 8, half_side=width)

    def test_archived_powers(self):
        evidence = HERE / "evidence"
        with (evidence / "regions.csv").open(newline="") as f:
            registered = {
                (r["group"], r["order"]): r for r in csv.DictReader(f) if r["case"] == "half"
            }
        with (evidence / "cuts.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 12)
        for row in rows:
            ref = registered[row["group"], row["order"]]
            for key in ("accepted_W", "far_W"):
                self.assertEqual(row[key], ref[key])
            if float(row["romberg_tolerance"]) == 1e-4:
                self.assertEqual(row["residual30_W"], ref["source_minus_input_W"])
            change = float(row["residual40_W"]) - float(row["residual30_W"])
            self.assertAlmostEqual(
                change - float(row["strip_W"]), float(row["closure_W"]), delta=2e-15
            )
