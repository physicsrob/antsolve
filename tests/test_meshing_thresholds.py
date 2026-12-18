"""Check threshold choices against raw samples and both registered decision files."""

from itertools import pairwise, product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tests import test_meshing_steps as steps
from tests.test_meshing_evidence import CASES, EVIDENCE, LAYOUTS, change, rows


def limits(data, layout, pairs):
    """Compute all distances before applying any threshold."""
    return {
        (probe, kind, hz): change(data[layout, a, hz][i], data[layout, b, hz][i])
        for (probe, a, b), (i, kind), hz in product(
            pairs, enumerate(("impedance", "gain")), CASES[layout[0]][1]
        )
    }


class ThresholdTests(unittest.TestCase):
    def test_standalone_replay_matches_archive_without_solver(self):
        with TemporaryDirectory() as out:
            subprocess.run(
                [sys.executable, "-I", "-S", EVIDENCE.parent / "thresholds.py", out], check=True
            )
            expected = rows(EVIDENCE / "thresholds.csv")
            for got, want in zip(rows(Path(out) / "thresholds.csv"), expected, strict=True):
                for field in ("search_worst", "extra_worst"):
                    self.assertAlmostEqual(
                        float(got.pop(field)), float(want.pop(field)), delta=1e-13
                    )
                self.assertEqual(got, want)

    def check_limit(self, row, prefix, differences):
        witness = row[f"{prefix}_probe"], row[f"{prefix}_quantity"], float(row[f"{prefix}_hz"])
        maximum = max(differences.values())
        self.assertEqual(differences[witness], maximum)
        self.assertAlmostEqual(float(row[f"{prefix}_worst"]), maximum, delta=1e-13)
        return maximum

    def test_joint_thresholds(self):
        archived = steps.MeshStepTests()
        samples, extra = archived.samples(), archived.samples(placements=True)
        paths = archived.decisions("paths.csv")
        confirmed = archived.decisions("confirmed.csv")
        pending = set(product(LAYOUTS, steps.PATHS, (0.01, 0.02, 0.03, 0.04, 0.05)))
        for row in rows(EVIDENCE / "thresholds.csv"):
            layout = row["family"], row["geometry"]
            rule, target = row["rule"], float(row["target"])
            key = layout, rule, target
            self.assertIn(key, pending)
            pending.remove(key)
            with self.subTest(decision=key):
                choices = {}
                for k, j in pairwise(steps.PATHS[rule]):
                    pairs = [
                        ("both" if m == p else "ordinary" if m == j else "drive", (k, k), (m, p))
                        for m, p in product((k, j), repeat=2)
                        if m != k or p != k
                    ]
                    choices[k] = limits(samples, layout, pairs)
                scores = {k: max(values.values()) for k, values in choices.items()}
                passing = [k for k, v in scores.items() if v <= target]
                k = min(passing) if passing else min(scores, key=scores.get)
                self.assertEqual(int(row["factor"]), k)
                self.assertEqual(int(row["met"]), int(bool(passing)))
                rounds = steps.PATHS[rule].index(k) + 1 if passing else len(choices)
                self.assertEqual(int(row["solves"]), 1 + 3 * rounds)
                worst = self.check_limit(row, "search", choices[k])
                moves = [(m, (k, "uniform"), (k, m)) for m in steps.MOVES]
                moves += [("drive", (k, "recut"), (k, "both"))]
                observed = self.check_limit(row, "extra", limits(extra, layout, moves))
                self.assertEqual(int(row["passed"]), int(observed <= target))
                if key in paths:
                    self.assertEqual(row["basis"], "registered")
                    for field in ("factor", "solves", "met", "passed"):
                        self.assertEqual(row[field], confirmed[key][field])
                    registered = max(
                        float(paths[key][m + "_change"]) for m in ("impedance", "gain")
                    )
                    self.assertAlmostEqual(worst, registered, delta=1e-13)
                    self.assertAlmostEqual(observed, float(confirmed[key]["worst"]), delta=1e-13)
                else:
                    self.assertEqual(row["basis"], "exploratory")
        self.assertFalse(pending)
