"""Independent checks for the signed-work hypothesis. No backend policy."""

from collections import Counter
import unittest

import numpy as np
import torch

from antsolve.kernels import Plan
from compatibility.validation.mesh import compare, fixtures, signed, theory
from compatibility.validation.mesh.subdivision import refined


def data(table):
    return compare.rows(fixtures.HERE / "evidence" / f"signed-{table}.csv")


def partition_without_resolving(group):
    """Re-express the original dipole current on shorter spans, without a new solve."""
    base = Plan(refined("half", 1))
    g = base.geometry()
    abc = base.solve(g)[-1]
    new = Plan(refined("half", selected=(group,)))
    sub = new.geometry()
    # On this straight z-directed wire find each child's parent by physical position.
    index = torch.argmin(abs(sub.center[:, None, 2] - g.center[None, :, 2]), dim=1)
    phase = theory.K * (sub.center[:, 2] - g.center[index, 2])
    a, b, c = (x[index] for x in abc)
    children = (a, b * phase.cos() - c * phase.sin(), c * phase.cos() + b * phase.sin())
    old, _, v = theory.account(base, g, abc, 32)
    changed, _, u = theory.account(new, sub, children, 32)
    before = v[signed.members("half", group, False)].sum()
    after = u[signed.members("half", group, True)].sum()
    return old, changed, after - before


class SignedStudyTests(unittest.TestCase):
    def test_repartition_without_resolving(self):
        old, new, difference = partition_without_resolving(10)
        for key in ("far_W", "accepted_W", "averaging_W", "operator_W"):
            self.assertAlmostEqual(old[key], new[key], delta=1e-14)
        self.assertGreater(abs(difference), 1e-6)
        self.assertAlmostEqual(
            difference, new["variation_passive_W"] - old["variation_passive_W"], delta=1e-14
        )
        self.assertAlmostEqual(difference, old["center_W"] - new["center_W"], delta=1e-14)

    def test_signed_orders_and_regional_accounting(self):
        p, s = data("predictions"), data("outcomes")
        keys = [
            (name, str(i))
            for name in fixtures.NAMES
            for i in range(1, len(fixtures.groups(name)) + 1)
        ]
        for table in (p, s):
            self.assertEqual([(r["case"], r["group"]) for r in table], keys)
        directions = Counter()
        for a, b in zip(p, s, strict=True):
            self.assertEqual(a["frequency_MHz"], b["frequency_MHz"])
            for row in (a, b):
                self.assertAlmostEqual(
                    100 * float(row["excess_W"]) / float(row["accepted_W"]),
                    float(row["defect_pp"]),
                    delta=1e-11,
                )
            for k in ("16", "32"):
                self.assertEqual(
                    int(a["direction" + k]),
                    np.sign(float(a["excess_W"]) * float(a["V" + k + "_W"])),
                )
                change = float(b["V" + k + "_W"]) - float(a["V" + k + "_W"])
                self.assertAlmostEqual(change, float(b["change_group" + k + "_W"]), delta=1e-17)
                self.assertAlmostEqual(
                    change + float(b["change_rest" + k + "_W"]),
                    float(b["excess_W"]) - float(a["excess_W"]),
                    delta=1e-17,
                )
            measured = round(abs(float(b["defect_pp"])), 6)
            expected = np.sign(round(abs(float(a["defect_pp"])), 6) - measured)
            self.assertEqual(expected, int(b["observed"]))
            directions[int(a["direction32"]), int(expected)] += 1
        self.assertEqual(
            directions, Counter({(1, 1): 50, (1, -1): 28, (-1, -1): 11, (-1, 1): 2, (1, 0): 2})
        )

    def test_frozen_picks_and_ranks(self):
        predictions, results = data("predictions"), data("outcomes")
        ranks = []
        for name in fixtures.NAMES:
            order = compare.nominations(name, predictions, "rank32")
            self.assertEqual(order, compare.nominations(name, predictions, "rank16"))
            p = [r for r in predictions if r["case"] == name]
            self.assertEqual(
                order,
                tuple(
                    int(r["group"])
                    for r in sorted(
                        p, key=lambda r: -np.sign(float(r["excess_W"])) * float(r["V32_W"])
                    )
                ),
            )
            outcomes = [r for r in results if r["case"] == name]
            errors = [round(abs(float(r["defect_pp"])), 6) for r in outcomes]
            for err, r in zip(errors, outcomes, strict=True):
                self.assertEqual(int(r["rank"]), 1 + sum(x < err for x in errors))
            ranks.append(int(outcomes[order[0] - 1]["rank"]))
        self.assertEqual(ranks, [1, 1, 9, 1, 1])
