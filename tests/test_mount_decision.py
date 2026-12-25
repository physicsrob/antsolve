"""Synthetic readings for the stock beam mount-position comparison."""

from unittest import TestCase
from unittest.mock import patch

from examples import compare_mounts


class MountDecisionTests(TestCase):
    def test_unknown_drawing_is_rejected_before_solve(self):
        with self.assertRaisesRegex(ValueError, "unknown drawing"):
            compare_mounts._score("weldedd", 70, **compare_mounts.BASELINE)

    def test_drawings_favor_different_positions(self):
        def score(drawing, position, **settings):
            offset = 2 if drawing == "separate" else 8
            change = 0.5 if drawing == "separate" else -0.5
            return offset + (change if position == 70 else 0)

        with patch.object(compare_mounts, "_score", side_effect=score) as read:
            status, witnesses, evidence = compare_mounts.compare()

        self.assertEqual((status, witnesses), ("physical reversal", ("separate", "welded")))
        self.assertEqual(evidence["separate"][0], 70)
        self.assertEqual(evidence["welded"][0], -70)
        calls = [(call.args, tuple(sorted(call.kwargs.items()))) for call in read.call_args_list]
        self.assertEqual(len(calls), len(set(calls)))

    def test_welded_mesh_flip_is_unresolved(self):
        def score(drawing, position, **settings):
            if position == -70:
                return 0
            return -0.5 if drawing == "welded" and settings["around"] == 16 else 0.5

        with patch.object(compare_mounts, "_score", side_effect=score):
            status, witnesses, evidence = compare_mounts.compare()

        self.assertEqual((status, witnesses), ("unresolved", ("welded",)))
        self.assertEqual(evidence["welded"],
                         ("unresolved", ("around", 16, -0.5), ("level", 1, 0.5)))
