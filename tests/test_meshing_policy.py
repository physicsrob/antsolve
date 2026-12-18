"""Synthetic sensitivity checks independent of any antenna or solver implementation."""

from types import SimpleNamespace
import unittest
from unittest.mock import patch

import torch

from experiments.meshing import selection as policy

LOOKS = ((15.0, 20.0), (75.0, 45.0))


def run(m, p, *, z=3 + 4j, gain=1.0, error=None):
    if error:
        return policy.Trial(m, p, 10 * m + p, (), error), None
    samples = (
        policy.Sample(7e6, z, 0.06, (1.0, 1.0)),
        policy.Sample(14e6, 50, 0.01, (0.0, gain)),
    )
    return policy.Trial(m, p, 10 * m + p, samples), object()


def choose(runs, **kwargs):
    return policy._choose(runs, 0.01, LOOKS, "max_solves", **kwargs)


class MeshPolicyTests(unittest.TestCase):
    def test_joint_refinement_hides_independent_changes(self):
        seed, both = run(1, 1), run(2, 2)
        self.assertTrue(choose([seed, both], separate=False).met)
        ordinary = run(2, 1, z=3 - 4j, gain=0.75)
        drive = run(1, 2, z=3 + 5j, gain=2)
        study = choose([seed, ordinary, drive, both])
        self.assertEqual(study.unresolved, ("impedance", "gain"))
        # Opposite reactances give equal magnitudes but distinct complex values.
        self.assertEqual(study.selected.impedance, policy.Change(8 / 5, 2, 1, 7e6, None))
        self.assertEqual(study.selected.gain, policy.Change(0.5, 1, 2, 14e6, LOOKS[1]))

    def test_minimax_tie_favors_smaller_checked_candidate(self):
        runs = [
            run(1, 1),
            run(2, 1, gain=0.4),
            run(1, 2),
            run(2, 2),
            run(3, 2),
            run(2, 3, gain=0.75),
            run(3, 3),
            run(4, 3, gain=0.75),
            run(3, 4),
            run(4, 4),
        ]
        study = choose(runs)
        self.assertEqual(study.unresolved, ("gain",))
        self.assertEqual([c.worst for c in study.checks], [0.6, 0.25, 0.25])
        self.assertIs(study.selected.candidate, runs[3][0])
        self.assertIs(study.solution, runs[3][1])

    def test_failed_probe_precludes_pass_but_next_complete_check_can_pass(self):
        runs = [run(1, 1), run(2, 1, error="singular"), run(1, 2), run(2, 2)]
        with self.assertRaisesRegex(ValueError, "incomplete"):
            choose(runs[:-1])
        study = choose(runs)
        self.assertIsNone(study.selected.worst)
        self.assertEqual(study.unresolved, ("impedance", "gain"))
        self.assertIs(study.solution, runs[0][1])
        retry = choose(runs + [run(3, 2), run(2, 3), run(3, 3)])
        self.assertTrue(retry.met)
        self.assertIs(retry.solution, runs[-1][1])
        self.assertEqual(retry.trials[1].error, "singular")
        self.assertIsNone(retry.checks[0].worst)

    def test_no_checked_result_returns_earliest_usable_or_raises(self):
        runs = [run(m, p, error="singular") for m, p in ((1, 1), (2, 1), (1, 2), (2, 2))]
        with self.assertRaisesRegex(ArithmeticError, "singular"):
            choose(runs)
        runs[1:] = [run(2, 1), run(1, 2), run(2, 2)]
        study = choose(runs)
        self.assertFalse(study.met)
        self.assertIs(study.solution, runs[1][1])
        self.assertIsNone(study.selected.worst)

    @patch.object(policy, "solve")
    def test_record_numerical_failures_but_propagate_input_errors(self, solve):
        mesh = SimpleNamespace(drive_parts=1, segment_count=11)

        def sample():
            return policy._sample({}, None, mesh, (7e6, 14e6), None, LOOKS, 1)

        for power in (0.0, -0.05):
            solve.return_value.accepted_power_w = torch.tensor([1.0, power])
            trial, solution = sample()
            self.assertIsNone(solution)
            self.assertIn("nonpositive", trial.error)
            self.assertFalse(trial.samples)
        solve.return_value.gain.assert_not_called()
        for exc in (torch.linalg.LinAlgError("singular"), ArithmeticError("nonfinite")):
            solve.side_effect = exc
            trial, solution = sample()
            self.assertIsNone(solution)
            self.assertEqual(trial.error, str(exc))
        solve.side_effect = ValueError("invalid geometry")
        with self.assertRaisesRegex(ValueError, "invalid geometry"):
            sample()
