"""Independently verify coverage and signed power arithmetic in the archived study."""

import csv
from itertools import product
import math
from pathlib import Path
import unittest

EVIDENCE = Path(__file__).resolve().parents[1] / "experiments/meshing/evidence"


def rows(filename):
    with (EVIDENCE / filename).open(newline="") as source:
        return list(csv.DictReader(source))


def key(r):
    return r["family"], r["geometry"], int(r["factor"]), float(r["hz"])


class EnergyEvidenceTests(unittest.TestCase):
    def test_all_and_only_uniform_free_space_candidates(self):
        frequencies = {
            "dipole": (299_792_458,),
            "yagi": (299_792_458,),
            "doublet_free": (7.1e6, 14.2e6, 28.4e6),
        }
        pending = {
            (family, label, k, hz)
            for family, sweep in frequencies.items()
            for label, k, hz in product(("start", "selected"), range(1, 5), sweep)
        }
        accepted = {
            key(r): float(r["accepted_w"]) for r in rows("search.csv") if r["factor"] == r["parts"]
        }
        for r in rows("energy.csv"):
            candidate = key(r)
            self.assertIn(candidate, pending)
            pending.remove(candidate)
            pin = float(r["accepted_w"])
            self.assertGreater(pin, 0)
            self.assertTrue(math.isclose(pin, accepted[candidate], rel_tol=1e-7))
        self.assertFalse(pending)

    def test_signed_differences_use_the_same_input_power(self):
        for r in rows("energy.csv"):
            with self.subTest(candidate=key(r)):
                pin, coarse, far = (float(r[q]) for q in ("accepted_w", "coarse_far_w", "far_w"))
                self.assertTrue(all(math.isfinite(w) and w > 0 for w in (pin, coarse, far)))
                self.assertEqual(float(r["residual_w"]), far - pin)
                self.assertEqual(float(r["quadrature_change_w"]), far - coarse)
                self.assertEqual(float(r["residual_fraction"]), (far - pin) / pin)
                self.assertEqual(float(r["quadrature_fraction"]), (far - coarse) / pin)
