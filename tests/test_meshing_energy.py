"""Independently verify coverage and signed power arithmetic in the archived study."""

import csv
from itertools import product
import math
from pathlib import Path
import unittest

EVIDENCE = Path(__file__).resolve().parents[1] / "experiments/meshing/evidence"
STUDIES = (("search.csv", "energy.csv"), ("steps.csv", "steps_energy.csv"))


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
        expected = {
            (family, label, k, hz)
            for family, sweep in frequencies.items()
            for label, k, hz in product(("start", "selected"), range(1, 5), sweep)
        }
        for source, audit in STUDIES:
            with self.subTest(audit=audit):
                accepted = {
                    key(r): float(r["accepted_w"])
                    for r in rows(source)
                    if r["factor"] == r["parts"]
                }
                measured = rows(audit)
                self.assertCountEqual(map(key, measured), expected)
                for r in measured:
                    pin = float(r["accepted_w"])
                    self.assertTrue(math.isclose(pin, accepted[key(r)], rel_tol=1e-7))

    def test_signed_differences_use_the_same_input_power(self):
        for _, audit in STUDIES:
            for r in rows(audit):
                with self.subTest(audit=audit, candidate=key(r)):
                    pin, coarse, far = (
                        float(r[q]) for q in ("accepted_w", "coarse_far_w", "far_w")
                    )
                    self.assertTrue(all(math.isfinite(w) and w > 0 for w in (pin, coarse, far)))
                    self.assertEqual(float(r["residual_w"]), far - pin)
                    self.assertEqual(float(r["quadrature_change_w"]), far - coarse)
                    self.assertEqual(float(r["residual_fraction"]), (far - pin) / pin)
                    self.assertEqual(float(r["quadrature_fraction"]), (far - coarse) / pin)
