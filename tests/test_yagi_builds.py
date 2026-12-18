"""Audit the physical errors sent to NEC2DX and the paired research records."""

import csv
from pathlib import Path
import unittest

import numpy as np

from examples.yagi_tolerances import REDESIGN, ROBUST
from experiments.design.yagi_builds import NOMINAL_ONLY, cases, margin_cases, misses
from experiments.design.yagi_checks import deck

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "experiments/design/evidence"


def read(path):
    with path.open(newline="", encoding="ascii") as stream:
        return list(csv.DictReader(stream))


def keys(rows):
    return [(int(r["seed"]), int(r["draw"]), r["plan"]) for r in rows]


class BuildChecks(unittest.TestCase):
    def test_physical_errors_in_fortran_input(self):
        draw = np.random.default_rng(20261220).uniform(-1, 1, 26)
        for (_, i, plan), (_, name, n, errors, points) in cases(None):
            if i != 1:
                break
            expected = draw.copy()
            if plan == "reflector_driven":
                expected[:2] /= 2
            if plan == "first_directors":
                expected[2:4] /= 2
            x = {"robust": ROBUST.numpy(), "nominal_only": NOMINAL_ONLY}.get(plan, REDESIGN.numpy())
            lines = deck(name, n, errors, points=points).decode("ascii").splitlines()
            self.assertEqual(lines[-4], "FR 0 41 0 0 430 0.25")
            self.assertEqual(lines[-2], "RP 0 1 181 1000 90 0 0 1")
            wires = np.array([r.split()[1:] for r in lines if r.startswith("GW ")], dtype=float)
            np.testing.assert_array_equal(wires[:, 1], [23, 11, 1, 11] + [23] * 12)
            np.testing.assert_array_equal(wires[:, 2], wires[:, 5])
            np.testing.assert_array_equal(wires[1:4, 2], np.full(3, wires[1, 2]))
            np.testing.assert_array_equal(wires[1:3, 7], [-0.006, 0.006])
            np.testing.assert_array_equal(wires[2:4, 4], [-0.006, 0.006])
            np.testing.assert_array_equal(wires[[0, -1], 2], [0, 2.98])
            start = np.delete(wires[:, 4], [2, 3])
            end = np.delete(wires[:, 7], [1, 2])
            np.testing.assert_array_equal(start, -end)
            positions = np.delete(wires[:, 2], [2, 3])[1:-1]
            actual = np.r_[end - start, positions] * 1000
            # GW coordinates have eight places in metres. A length uses two coordinates.
            np.testing.assert_allclose(actual - x, expected, atol=1.01e-5, rtol=0)

    def test_original_32_draws(self):
        initial = read(EVIDENCE / "yagi_initial.csv")
        self.assertEqual(keys(initial), [k for k, _ in cases(None, initial=True)])
        earlier = [r for r in read(EVIDENCE / "yagi_checks.csv") if r["error_bound_mm"] == "1.0"]
        self.assertEqual(len(earlier), 32)
        for prev, row in zip(earlier, initial[:96:3], strict=True):
            self.assertEqual(row["plan"], "redesign")
            self.assertEqual(prev["draw"], row["draw"])
            for key, places in (("min_rejection_db", 2), ("min_realized_dbi", 3), ("max_swr", 3)):
                self.assertEqual(f"{float(row[key]):.{places}f}", prev["redesign_" + key])

    def test_alternative_meshes_reuse_the_first_32_builds(self):
        full = read(ROOT / "benchmarks/results/yagi_builds.csv")
        self.assertEqual(keys(full), [key for key, _ in cases(None)])
        for n in (19, 27):
            rows = read(EVIDENCE / f"yagi_mesh{n}.csv")
            self.assertEqual(keys(rows), keys(full[:160]))
            for (_, full_job), (key, mesh_job) in zip(cases(None), cases(None, segments=n)):
                self.assertEqual(mesh_job[2], n)
                self.assertEqual(mesh_job[-1], 41)
                np.testing.assert_array_equal(mesh_job[3], full_job[3], err_msg=str(key))

    def test_swr_at_design_frequencies(self):
        full = read(ROOT / "benchmarks/results/yagi_builds.csv")
        target = read(ROOT / "benchmarks/results/yagi_swr.csv")
        subset = [
            r for r in full if r["plan"] in ("redesign", "reflector_driven", "first_directors")
        ]
        self.assertEqual(keys(target), keys(subset))
        for row, band in zip(target, subset, strict=True):
            worst = max(float(row[f"swr_{f}"]) for f in (430, 435, 440))
            self.assertLessEqual(worst, float(band["max_swr"]))

    def test_limits_are_inclusive(self):
        self.assertFalse(misses([[25.0, 16.0, 1.5]]).any())
        outside = [[24.99, 16, 1.5], [25, 15.9999, 1.5], [25, 16, 1.5001]]
        np.testing.assert_array_equal(misses(outside), np.eye(3, dtype=bool))

    def test_margin_check_uses_identical_physical_errors_on_three_meshes(self):
        draws = np.random.default_rng(20261221).uniform(-1, 1, (32, 26))
        arrangements = {
            "redesign": "redesign",
            "first_directors": "redesign",
            "robust": "robust",
            "higher_gain": "margin",
        }
        keys = []
        for key, job in margin_cases(None):
            seed, draw, plan, n = key
            _, name, segments, delta, points = job
            self.assertEqual((seed, segments, points), (20261221, n, 41))
            keys.append((draw, plan, n))
            expected = draws[draw - 1].copy() if draw else np.zeros(26)
            if plan == "first_directors":
                expected[2:4] /= 2
            self.assertEqual(name, arrangements[plan])
            np.testing.assert_array_equal(delta, expected)
        self.assertEqual(
            keys,
            [(i, plan, n) for i in range(33) for plan in arrangements for n in (19, 23, 27)],
        )
        rows = read(EVIDENCE / "yagi_margin.csv")
        self.assertEqual(keys, [(int(r["draw"]), r["plan"], int(r["segments"])) for r in rows])
        self.assertTrue(all(int(r["seed"]) == 20261221 for r in rows))
