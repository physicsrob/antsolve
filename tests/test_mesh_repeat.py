"""Check physical membership after splitting the first original group."""

import unittest

import numpy as np

from compatibility.validation.mesh import repeat
from compatibility.validation.mesh.fixtures import NAMES, groups
from antsolve.kernels import Plan


def spans(plan):
    g = plan.geometry()
    c = g.center.numpy()
    d = (g.direction * g.length[:, None]).numpy() / 2
    return np.column_stack((plan.tags, c - d, c + d, g.radius.numpy()))


class RepeatTests(unittest.TestCase):
    def test_unsplit_indices_keep_their_original_endpoints(self):
        for name in NAMES:
            original = Plan(repeat.model(name, ()))
            before = spans(original)
            eligible = groups(name)
            for first in range(1, len(eligible) + 1):
                plan = Plan(repeat.model(name, (first,)))
                after = spans(plan)
                mapped = dict(repeat.remaining(name, first))
                self.assertEqual(set(mapped), set(range(1, len(eligible) + 1)) - {first})
                self.assertEqual(plan.voltage[plan.feeds].tolist(), [1])
                np.testing.assert_allclose(
                    after[plan.feeds], before[original.feeds], atol=2e-15, rtol=0
                )
                for group, indices in mapped.items():
                    old = [
                        np.flatnonzero(original.tags == tag)[i - 1]
                        for tag, i in eligible[group - 1]
                    ]
                    np.testing.assert_allclose(after[indices], before[old], atol=2e-15, rtol=0)

    def test_conditional_predictions_and_outcomes(self):
        predicted = repeat.read("repeat-predictions")
        outcomes = repeat.read("repeat-outcomes")
        self.assertEqual((len(predicted), len(outcomes)), (88, 88))
        for name, order in repeat.original_order():
            rows = [r for r in predicted if r["case"] == name]
            results = [r for r in outcomes if r["case"] == name]
            for table in (rows, results):
                keys = [(int(r["first"]), int(r["group"])) for r in table]
                self.assertEqual(keys, [(order[0], i) for i in sorted(order[1:])])
            for k in (16, 32):
                scores = [float(r["excess_W"]) * float(r[f"V{k}_W"]) for r in rows]
                ranking = sorted(range(len(rows)), key=lambda i: -scores[i])
                for rank, i in enumerate(ranking, 1):
                    self.assertEqual(int(rows[i][f"rank{k}"]), rank)
                    self.assertEqual(int(rows[i][f"direction{k}"]), np.sign(scores[i]))
            errors = [round(abs(float(r["defect_pp"])), 6) for r in results]
            for p, r, d in zip(rows, results, errors, strict=True):
                self.assertEqual(order[int(p["original_rank32"]) - 1], int(p["group"]))
                defect = 100 * (float(r["far_W"]) / float(r["accepted_W"]) - 1)
                before = abs(float(p["defect_pp"]))
                self.assertAlmostEqual(float(r["defect_pp"]), defect)
                self.assertAlmostEqual(float(r["change_abs_pp"]), abs(defect) - before)
                self.assertEqual(int(r["observed"]), np.sign(round(before, 6) - d))
                self.assertEqual(int(r["rank"]), 1 + sum(e < d for e in errors))
                self.assertEqual(int(r["tied_others"]), errors.count(d) - 1)
