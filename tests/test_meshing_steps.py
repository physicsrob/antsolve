"""Verify the follow-up mesh decisions directly from the per-frequency observations."""

from itertools import pairwise, product
import math
import unittest

from tests.test_meshing_evidence import CASES, EVIDENCE, LAYOUTS, change, rows
from tests.test_meshing_verification import values

ORDINARY = {"dipole": 16, "yagi": 49, "doublet_soil": 58, "doublet_free": 58}
PATHS = {"increment": (1, 2, 3, 4, 5), "double": (1, 2, 4, 8)}
MOVES = ("near", "far", "recut", "both")


class MeshStepTests(unittest.TestCase):
    def samples(self, placements=False):
        if placements:
            cells = set(product(range(1, 5), ("uniform", *MOVES)))
        else:
            cells = {
                cell
                for path in PATHS.values()
                for pair in pairwise(path)
                for cell in product(pair, repeat=2)
            }
        data = {}
        for r in rows(EVIDENCE / ("placements.csv" if placements else "steps.csv")):
            name = r["family"]
            if placements:
                cell = int(r["candidate"]), r["configuration"]
            else:
                m, p = cell = int(r["factor"]), int(r["parts"])
                self.assertEqual(int(r["segments"]), ORDINARY[name] * m + p)
                look = (60, 15) if name.startswith("doublet") else (0, 0)
                self.assertEqual((float(r["azimuth"]), float(r["elevation"])), look)
            key = (name, r["geometry"]), cell, float(r["hz"])
            self.assertNotIn(key, data)
            z, gain, watts = data[key] = values(r)
            self.assertTrue(all(map(math.isfinite, (z.real, z.imag, gain, watts))))
            self.assertTrue(gain > 0 and watts > 0 and math.isclose(watts, 0.5 * (1 / z).real))
        expected = {(a, c, f) for a, c in product(LAYOUTS, cells) for f in CASES[a[0]][1]}
        self.assertEqual(set(data), expected)
        return data

    def decisions(self, filename):
        result = {}
        for r in rows(EVIDENCE / filename):
            key = (r["family"], r["geometry"]), r["rule"], float(r["target"])
            self.assertNotIn(key, result)
            result[key] = r
        self.assertEqual(set(result), set(product(LAYOUTS, PATHS, (0.01, 0.05))))
        return result

    def test_first_pass_or_minimax_including_actual_work(self):
        data = self.samples()
        for (layout, rule, target), r in self.decisions("paths.csv").items():
            hz = CASES[layout[0]][1]
            size = ORDINARY[layout[0]] + 1
            tried = {(1, 1)}
            scores = {}
            for k, next_k in pairwise(PATHS[rule]):
                probes = ((next_k, k), (k, next_k), (next_k, next_k))
                tried.update(probes)
                scores[k] = [
                    max(
                        (change(data[layout, (k, k), f][i], data[layout, c, f][i]), f, *c)
                        for c, f in product(probes, hz)
                    )
                    for i in range(2)
                ]
                if max(scores[k])[0] <= target:
                    break
            best = min(scores, key=lambda k: max(scores[k])[0])
            self.assertEqual(int(r["factor"]), best)
            self.assertEqual(int(r["segments"]), size * best)
            self.assertEqual(int(r["met"]), int(max(scores[best])[0] <= target))
            self.assertEqual(int(r["solves"]), len(tried))
            self.assertEqual(int(r["largest"]), size * next_k)
            for name, limit in zip(("impedance", "gain"), scores[best], strict=True):
                self.assertAlmostEqual(float(r[f"{name}_change"]), limit[0], delta=1e-13)
                self.assertEqual(
                    tuple(float(r[f"{name}_{s}"]) for s in ("hz", "factor", "parts")), limit[1:]
                )

    def test_all_placements_and_joint_confirmation(self):
        seed, data = self.samples(), self.samples(placements=True)
        for (a, (k, move), f), measured in data.items():
            if move == "uniform":
                for x, y in zip(measured, seed[a, (k, k), f], strict=True):
                    self.assertLessEqual(change(x, y), 1e-7)
        paths = self.decisions("paths.csv")
        for key, r in self.decisions("confirmed.csv").items():
            for field in ("factor", "met", "solves", "largest"):
                self.assertEqual(r[field], paths[key][field])
            a, _, target = key
            k = int(r["factor"])
            scores = {}
            for name in (*MOVES, "drive"):
                left, right = ("recut", "both") if name == "drive" else ("uniform", name)
                scores[name] = max(
                    change(data[a, (k, left), f][i], data[a, (k, right), f][i])
                    for f, i in product(CASES[a[0]][1], range(2))
                )
                self.assertAlmostEqual(float(r[name]), scores[name], delta=1e-13)
            worst = max(scores.values())
            self.assertAlmostEqual(float(r["worst"]), worst, delta=1e-13)
            self.assertEqual(int(r["passed"]), int(worst <= target))
