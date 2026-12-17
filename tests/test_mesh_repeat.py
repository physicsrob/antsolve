"""Check physical membership after splitting the first original group."""

import unittest

import numpy as np

from compatibility.validation.mesh import repeat
from compatibility.validation.mesh.fixtures import NAMES, groups
from necneo.kernels import Plan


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
