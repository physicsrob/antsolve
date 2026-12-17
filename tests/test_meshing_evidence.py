"""Recompute every mesh decision from the archived samples using the standard library."""

import csv
from itertools import product
import math
from pathlib import Path
import unittest

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
EVIDENCE = EXPERIMENTS / "meshing" / "evidence"
# Ordinary segments before refinement, and the exact sampling frequencies in Hz.
CASES = {
    "dipole": (20, (299_792_458,)),
    "yagi": (62, (299_792_458,)),
    "doublet_soil": (48, (7.1e6, 14.2e6, 28.4e6)),
    "doublet_free": (48, (7.1e6, 14.2e6, 28.4e6)),
}
LAYOUTS = tuple(product(CASES, ("start", "selected")))


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def change(a, b):
    return abs(b - a) / max(abs(a), abs(b)) if a or b else 0.0


def choose(data, frequencies, rule, request, target):
    visited = {(1, 1)}
    changes = {}
    for k in range(1, 5):
        probes = [(k + 1, k + 1)]
        if rule == "separate":
            probes.extend(((k + 1, k), (k, k + 1)))
        visited.update(probes)
        changes[k] = tuple(
            max(
                change(data[k, k, hz][i], data[m, p, hz][i])
                for (m, p), hz in product(probes, frequencies)
            )
            for i in range(2 if request == "joint" else 1)
        )
        if max(changes[k]) <= target:
            return k, True, len(visited), changes[k]
    best = min(changes, key=lambda i: (max(changes[i]), i))
    return best, False, len(visited), changes[best]


class MeshEvidenceTests(unittest.TestCase):
    def samples(self):
        grids = {layout: {} for layout in LAYOUTS}
        for r in rows(EVIDENCE / "search.csv"):
            name = r["family"]
            grid = grids[name, r["geometry"]]
            m, p, hz = int(r["factor"]), int(r["parts"]), float(r["hz"])
            self.assertNotIn((m, p, hz), grid)
            self.assertEqual(int(r["segments"]), CASES[name][0] * m + p)
            z = complex(float(r["resistance_ohm"]), float(r["reactance_ohm"]))
            watts, gain = float(r["accepted_w"]), float(r["gain"])
            self.assertTrue(all(map(math.isfinite, (z.real, z.imag, watts, gain))))
            self.assertGreater(gain, 0)
            self.assertGreater(watts, 0)
            self.assertTrue(math.isclose(watts, 0.5 * (1 / z).real, rel_tol=1e-10))
            grid[m, p, hz] = z, gain
        for (name, geometry), grid in grids.items():
            samples = product(range(1, 6), range(1, 6), CASES[name][1])
            self.assertEqual(set(grid), {(m, p, f) for m, p, f in samples if abs(m - p) <= 1})
        return grids

    def test_original_examples_match_archived_seed_impedance_and_linear_gain(self):
        grids = self.samples()
        for r in rows(EXPERIMENTS / "design" / "evidence" / "transfer.csv"):
            if (r["factor"], r["drive_parts"]) != ("1", "1"):
                continue
            if r["step"] != "0" and r["selected"] != "1":
                continue
            name = "doublet_soil" if r["problem"] == "doublet" else r["problem"]
            grid = grids[name, "start" if r["step"] == "0" else "selected"]
            z, gain = grid[1, 1, float(r["MHz"]) * 1e6]
            reference = complex(float(r["R_ohm"]), float(r["X_ohm"]))
            self.assertLess(change(z, reference), 1e-7)
            if name != "dipole":  # The dipole's earlier objective measured mismatch.
                self.assertLess(change(gain, float(r["metric"])), 1e-7)

    def test_every_decision_including_cost_and_unmet_requests(self):
        grids = self.samples()
        pending = set(
            product(LAYOUTS, ("together", "separate"), ("impedance", "joint"), (0.01, 0.05))
        )
        for r in rows(EVIDENCE / "choices.csv"):
            layout = r["family"], r["geometry"]
            rule, request, target = r["rule"], r["request"], float(r["target"])
            key = layout, rule, request, target
            self.assertIn(key, pending)
            pending.remove(key)
            ordinary, hz = CASES[layout[0]]
            k, met, solves, changes = choose(grids[layout], hz, rule, request, target)
            with self.subTest(choice=key):
                self.assertEqual(int(r["factor"]), k)
                self.assertEqual(int(r["segments"]), (ordinary + 1) * k)
                self.assertEqual(r["met"], str(int(met)))
                self.assertEqual(int(r["solves"]), solves)
                self.assertAlmostEqual(float(r["impedance_change"]), changes[0], delta=1e-13)
                if request == "joint":
                    self.assertAlmostEqual(float(r["gain_change"]), changes[1], delta=1e-13)
                else:
                    self.assertEqual(r["gain_change"], "")
        self.assertFalse(pending)
