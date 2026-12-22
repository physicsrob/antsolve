"""Exercise the search including cases that should remain unresolved."""

from unittest import TestCase

from .search import MAX_STEP, MAX_X, Unresolved, crossing, sweep


class Search(TestCase):
    def test_asymmetric_reactance(self):
        values = {}

        def evaluate(f):
            t = f / 934.56789
            values[f] = 280 * (t - 1 / t)
            return values[f]

        root = crossing(evaluate, sweep(74, 2))
        self.assertLessEqual(abs(values[root]), MAX_X)
        self.assertAlmostEqual(root / 934.56789, 1, delta=1e-5)
        self.assertTrue(
            any(
                abs(f / root - 1) <= MAX_STEP and x * values[root] <= 0 and f != root
                for f, x in values.items()
            )
        )

    def test_exact(self):
        values = []

        def evaluate(f):
            values.append(f)
            return f - 225

        self.assertEqual(crossing(evaluate, [200, 225, 260]), 225)
        self.assertTrue(any(225 < x <= 225 * (1 + MAX_STEP) for x in values))
        self.assertTrue(any(225 > x >= 225 * (1 - MAX_STEP) for x in values))

    def test_unresolved(self):
        for reactance in (
            lambda x: 1,
            lambda x: 225 - x,
            lambda x: (-1 if x < 225 else 1),
            lambda x: (x - 215) * (x - 235) * (x - 245),
        ):
            with self.assertRaises(Unresolved):
                crossing(reactance, range(200, 261, 10))

    def test_nonfinite(self):
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            crossing(lambda x: float("nan"), [100, 200])
