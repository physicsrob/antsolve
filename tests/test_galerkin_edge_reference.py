"""Run these independent endpoint checks in the SciPy environment."""

from importlib.util import find_spec
import unittest

import numpy as np

from tests.reference.wire.line_data import AXES, independent, LIMIT, extended, rotated, supplied


class EdgeEvidence(unittest.TestCase):
    @unittest.skipIf(np.finfo(np.longdouble).nmant < 63, "needs extended precision")
    def test_direct_hessian_against_an_independent_weak_integral(self):
        inputs, targets = supplied()
        actual, drift = independent(inputs)
        self.assertLessEqual(drift, LIMIT / 10)
        self.assertLess((abs(actual - targets) / (1 + abs(targets))).max(), LIMIT)


@unittest.skipUnless(find_spec("scipy"), "needs SciPy")
class EdgeReference(unittest.TestCase):
    def check_suite(self, inputs, reference):
        from tests.reference.wire.line_reference import converged, original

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
