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


class Checkpoint(TestCase):
    def test_resume_and_reject_different_search(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from .predict import collect

        solved = []

        def setup(height):
            def evaluate(x):
                solved.append(x)
                return dict(image_R_ohm=50, image_X_ohm=x - 210)

            return dict(height_mm=height), "MHz", (200, 230, 260), evaluate

        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            path = Path(tmp) / "partial.csv"
            cols = ["height_mm", "MHz", "image_R_ohm", "image_X_ohm"]
            collect(path, cols, [(330,)], setup)
            complete = path.read_text()
            path.write_text("\n".join(complete.splitlines()[:3]) + "\n")
            solved.clear()
            collect(path, cols, [(330,)], setup)
            self.assertEqual(path.read_text(), complete)
            self.assertEqual(solved[0], 260)
            with self.assertRaisesRegex(ValueError, "existing trace diverged"):
                collect(path, cols, [(331,)], setup)
