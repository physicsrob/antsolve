"""Synthetic objectives keep the search protocol independent of the solver."""

import csv
from io import StringIO
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

import torch

from experiments.design.search import search, write_training


class SearchTests(unittest.TestCase):
    def test_scaled_ascent_projection_and_first_tie(self):
        seen = []

        def score(x):
            self.assertEqual(x.dtype, torch.float64)
            self.assertEqual(x.device.type, "cpu")
            seen.append(tuple(x.tolist()))
            return x[0] - 2 * x[1]

        start = (2.75, 5.1)
        trials, best = search(score, start, (-1.0, 5.0), (3.0, 5.5))
        self.assertEqual(len(seen), 31)
        self.assertEqual([t.x for t in trials], seen)
        self.assertEqual(seen[0], start)
        # Half-ranges 2 and 0.25 give scaled gradients 2 and -0.5.
        self.assertAlmostEqual(seen[1][0], 2.75 + 2 * 0.08 * 2 / (2 + 1e-8), places=14)
        self.assertAlmostEqual(seen[1][1], 5.1 - 0.25 * 0.08 * 0.5 / (0.5 + 1e-8), places=14)
        for (x, y), value in trials:
            self.assertTrue(-1 <= x <= 3 and 5 <= y <= 5.5)
            self.assertEqual(value, x - 2 * y)
        self.assertEqual(best, 6)
        self.assertTrue(all(t.x == (3.0, 5.0) for t in trials[best:]))

    def test_nonmonotone_scores_and_repeatability(self):
        def run():
            return search(lambda x: -((x[0] - 0.3) ** 2), (0.0,), (-1.0,), (1.0,))

        trials, best = run()
        self.assertEqual(run(), (trials, best))
        scores = [t.score for t in trials]
        self.assertEqual(best, scores.index(max(scores)))
        self.assertGreater(trials[best].score, max(scores[0], scores[-1]))

    def test_failures_are_visible(self):
        box = (0.0,), (-1.0,), (1.0,)
        with self.assertRaisesRegex(FloatingPointError, "score at step 0"):
            search(lambda x: x[0] * torch.nan, *box)
        with self.assertRaisesRegex(FloatingPointError, "gradient at step 0"):
            search(lambda x: x[0].sqrt(), *box)
        with self.assertRaisesRegex(ValueError, "undefined power"):
            search(Mock(side_effect=ValueError("undefined power")), *box)
        with self.assertRaisesRegex(ValueError, "bounds"):
            search(lambda x: x[0], (3.0,), (-1.0,), (1.0,))

    def test_csv_keeps_initial_point_and_freezes_one_mesh_per_problem(self):
        def evaluate(x, mesh):
            return -((x[0] - 0.25) ** 2), None

        problems = [
            SimpleNamespace(
                name=name,
                variables=(var,),
                start=(0.25,),
                lower=(0.0,),
                upper=(1.0,),
                mesh=Mock(return_value=object()),
                evaluate=Mock(side_effect=evaluate),
            )
            for name, var in [("one", "length"), ("two", "spacing")]
        ]
        stream = StringIO()
        write_training(problems, stream)
        rows = list(csv.DictReader(StringIO(stream.getvalue())))
        self.assertEqual(len(rows), 62)
        for p in problems:
            p.mesh.assert_called_once_with()
            self.assertEqual(p.evaluate.call_count, 31)
            for call in p.evaluate.call_args_list:
                self.assertIs(call.args[1], p.mesh.return_value)
            group = [r for r in rows if r["problem"] == p.name]
            self.assertEqual([int(r["step"]) for r in group], list(range(31)))
            self.assertEqual([int(r["selected"]) for r in group], [1] + [0] * 30)
            self.assertTrue(all(r["feasible"] == "1" for r in group))
            self.assertEqual(group[0][p.variables[0]], "0.25")
        self.assertEqual(rows[0]["spacing"], "")
        self.assertEqual(rows[-1]["length"], "")


if __name__ == "__main__":
    unittest.main()
