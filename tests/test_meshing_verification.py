"""Audit the held-out comparisons independently of the solver and research scripts."""

from itertools import product
import math
import unittest

from tests.test_meshing_evidence import CASES, EVIDENCE, LAYOUTS, change, rows

CANDIDATES = range(1, 5)
CHALLENGES = ("shift", "ordinary", "drive", "finer")


def values(row):
    z = complex(float(row["resistance_ohm"]), float(row["reactance_ohm"]))
    return z, float(row["gain"]), float(row["accepted_w"])


def decision(row):
    layout = row["family"], row["geometry"]
    return layout, row["rule"], row["request"], float(row["target"])


class MeshVerificationTests(unittest.TestCase):
    def replay(self, prefix=""):
        search = {
            ((r["family"], r["geometry"]), int(r["factor"]), float(r["hz"])): values(r)
            for r in rows(EVIDENCE / ("steps.csv" if prefix else "search.csv"))
            if r["factor"] == r["parts"]
        }
        samples = {}
        for r in rows(EVIDENCE / f"{prefix}replay.csv"):
            layout = r["family"], r["geometry"]
            k, check, hz = int(r["candidate"]), r["challenge"], float(r["hz"])
            key = layout, k, check, hz
            self.assertNotIn(key, samples)
            sizes = {
                "uniform": (k, k),
                "shift": (k, k),
                "ordinary": (k + 2, k),
                "drive": (k, k + 2),
                "finer": (6, 6),
            }
            self.assertEqual((int(r["factor"]), int(r["parts"])), sizes[check])
            z, gain, watts = samples[key] = values(r)
            self.assertTrue(all(map(math.isfinite, (z.real, z.imag, gain, watts))))
            self.assertGreater(gain, 0)
            self.assertGreater(watts, 0)
            self.assertTrue(math.isclose(watts, 0.5 * (1 / z).real, rel_tol=1e-10))
            if check == "uniform":
                for a, b in zip(samples[key], search[layout, k, hz], strict=True):
                    self.assertLessEqual(change(a, b), 1e-7, key)
        expected = {
            (layout, k, check, hz)
            for layout, k, check in product(LAYOUTS, CANDIDATES, ("uniform", *CHALLENGES))
            for hz in CASES[layout[0]][1]
        }
        self.assertEqual(set(samples), expected)
        # The same finer mesh anchors all four comparisons of a given layout.
        for layout in LAYOUTS:
            for hz in CASES[layout[0]][1]:
                finer = {samples[layout, k, "finer", hz] for k in CANDIDATES}
                self.assertEqual(len(finer), 1)
        return samples

    def test_all_frozen_choices_and_transfers(self):
        self.check_choices("")
        self.check_choices("steps_")

    def check_choices(self, prefix):
        samples = self.replay(prefix)

        def changes(layout, k, request):
            indices = (0, 1) if request == "joint" else (0,)
            return {
                check: max(
                    change(samples[layout, k, "uniform", hz][i], samples[layout, k, check, hz][i])
                    for hz, i in product(CASES[layout[0]][1], indices)
                )
                for check in CHALLENGES
            }

        if prefix:
            choices = {decision(dict(r, request="joint")): r for r in rows(EVIDENCE / "paths.csv")}
            pending = set(product(LAYOUTS, ("increment", "double"), ("joint",), (0.01, 0.05)))
        else:
            choices = {decision(r): r for r in rows(EVIDENCE / "choices.csv")}
            pending = set(
                product(LAYOUTS, ("together", "separate"), ("impedance", "joint"), (0.01, 0.05))
            )
        self.assertEqual(set(choices), pending)
        for r in rows(EVIDENCE / f"{prefix}verification.csv"):
            key = decision(r)
            self.assertIn(key, pending)
            pending.remove(key)
            layout, rule, request, target = key
            with self.subTest(decision=key):
                for field in ("factor", "met", "solves"):
                    self.assertEqual(r[field], choices[key][field])
                k = int(r["factor"])
                if not prefix:
                    rounds = k if r["met"] == "1" else 4
                    self.assertEqual(
                        int(r["solves"]), 1 + rounds * (3 if rule == "separate" else 1)
                    )
                measured = changes(layout, k, request)
                worst = max(measured.values())
                for name, value in measured.items():
                    self.assertAlmostEqual(float(r[name]), value, delta=1e-13)
                self.assertAlmostEqual(float(r["worst"]), worst, delta=1e-13)
                self.assertEqual(r["passed"], str(int(worst <= target)))
                any_pass = any(
                    max(changes(layout, i, request).values()) <= target for i in CANDIDATES
                )
                self.assertEqual(r["any_factor"], str(int(any_pass)))
                if layout[1] == "start":
                    transferred = changes((layout[0], "selected"), k, request)
                    self.assertAlmostEqual(
                        float(r["transfer_max"]), max(transferred.values()), delta=1e-13
                    )
                else:
                    self.assertEqual(r["transfer_max"], "")
        self.assertFalse(pending)
