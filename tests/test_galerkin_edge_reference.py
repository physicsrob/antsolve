"""Run these independent endpoint checks in the SciPy environment."""

import csv
from importlib.util import find_spec
import unittest

import numpy as np

from experiments.integration.line_data import AXES, EVIDENCE, LIMIT, extended, rotated, supplied


class EdgeEvidence(unittest.TestCase):
    def test_deck_interactions_accounted_for_before_assembly(self):
        def rows(name):
            with (EVIDENCE / (name + ".csv")).open() as f:
                return list(csv.DictReader(f))

        # Count every visit, including repeated geometry and images.
        decks = {r["case"] for r in rows("line-decks")}
        counts = {
            r["case"]: int(r["angled"])
            for r in rows("usage")
            if r["case"] in decks and int(r["angled"])
        }
        self.assertEqual(sum(counts.values()), 165)
        pairs = rows("line-pairs")
        for form in ("weak", "regular", "edges", "edges-12"):
            group = [r for r in pairs if r["form"] == form]
            with self.subTest(form=form):
                self.assertEqual(len(group), len(counts))
                self.assertEqual({r["case"]: int(r["pairs"]) for r in group}, counts)
                self.assertTrue(all(float(r["reference_drift"]) <= LIMIT / 10 for r in group))
                self.assertTrue(
                    all(float(r["scaled"]) <= LIMIT and int(r["misses"]) == 0 for r in group)
                )

        reference = [r for r in rows("line-reference-pairs") if r["method"] == "edges"]
        expected = {f"{case}/{i}" for case, n in counts.items() for i in range(1, n + 1)}
        self.assertCountEqual([r["case"] for r in reference], expected)
        self.assertTrue(
            all(r["converged"] == "True" and float(r["scaled"]) <= LIMIT for r in reference)
        )


@unittest.skipUnless(find_spec("scipy"), "needs SciPy")
class EdgeReference(unittest.TestCase):
    def check_suite(self, inputs, reference):
        from experiments.integration.line_reference import converged, original

        order = [original.PARAMETERS.index(x.replace("r", "u").replace("s", "v")) for x in AXES[1:]]
        for (name, geometry), target in zip(inputs.items(), reference, strict=True):
            with self.subTest(pair=name):
                m, d, change, n = converged(original.Pair(**geometry))
                est = np.concatenate((m[None], d))
                self.assertTrue(np.all(change <= 2e-12 * (1 + abs(est))))
                pred = np.concatenate((m[None], d[order]))
                self.assertLess((abs(pred - target) / (1 + abs(target))).max(), LIMIT)

    def test_supplied_direct_first_derivatives(self):
        self.check_suite(*supplied())

    @unittest.skipIf(np.finfo(np.longdouble).nmant < 63, "needs extended precision")
    def test_original_contacts_and_thresholds(self):
        self.check_suite(*extended())
        self.check_suite(*rotated())


if __name__ == "__main__":
    unittest.main()
