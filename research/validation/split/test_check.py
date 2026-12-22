"""Replay synthetic trials and power budgets independently of the field solver."""

from contextlib import redirect_stdout
from io import StringIO
import unittest

from .check import BLOCK, C, check_point, check_slopes, resonance_shift, resonant


def crossing():
    return [
        dict(variant="main", role=role, x=x, G_mS=18, B_mS=b)
        for role, x, b in (
            ("bracket", 1, 1),
            ("bracket", 1.045, -1),
            ("zero", 1.0225, 0),
        )
    ]


def variations():
    for method, grid in (("volume", (5, 7)), ("surface", (1, 2, 3))):
        for level in grid:
            for side, scale in (("near", 1.0), ("far", 0.2)):
                delta = (0.1 / level) if method == "surface" else 0
                yield dict(
                    method=method,
                    resolution=level,
                    side=side,
                    dG_S=(1 + delta) * scale,
                    dB_S=-0.1 * scale,
                    heat_W=(0.9 + delta) * scale,
                )


class Replay(unittest.TestCase):
    def test_every_zero_has_a_matching_direct_evaluation(self):
        rows = crossing()
        self.assertEqual(resonant(rows, "main"), 1.0225)
        for change in (
            {"x": 1.02251},
            {"variant": "fine"},
            {"B_mS": 0.05},
            {"role": "trial"},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                resonant([*rows[:2], dict(rows[-1], **change)], "main")
        for short in (rows[:2], rows + rows[-1:]):
            with self.assertRaises(ValueError):
                resonant(short, "main")

    def test_shift_uses_independent_empty_resonances(self):
        measured, prediction = resonance_shift(crossing(), 1.09)
        other, second = resonance_shift(crossing(), 1.05)
        self.assertAlmostEqual(measured, 6.66, places=2)
        self.assertEqual(other, measured)
        self.assertAlmostEqual(prediction, 100 * (1 - 1.0225 / 1.09))
        self.assertLess(second, prediction)
        with self.assertRaises(ValueError):
            resonance_shift(crossing(), 0)

    def test_power_angular_and_frequency_checks_are_independent(self):
        row = dict(
            x=1.01,
            MHz=1.01 * C / BLOCK.perimeter / 1e6,
            G_mS=16,
            B_mS=-0.3,
            residual=1e-13,
            accepted_mW=8,
            radiated_mW=7.99,
            radiated8_mW=7.99,
        )
        check_point(row)
        for change in (
            {"accepted_mW": 8.1},
            {"radiated8_mW": 8},
            {"radiated_mW": 7.8, "radiated8_mW": 7.8},
            {"x": 1.0},
            {"B_mS": float("nan")},
            {"residual": 1e-5},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_point(dict(row, **change))

    def test_slope_identity_and_refinement_controls(self):
        rows = list(variations())
        with redirect_stdout(StringIO()):
            check_slopes(rows)
            for i, change in (
                (0, {"dG_S": 2.0}),
                (2, {"heat_W": 0.1}),
                (3, {"heat_W": 0}),
                (4, {"side": "far"}),
                (-1, {"dB_S": 2.0}),
                (-2, {"heat_W": float("nan")}),
            ):
                sample = list(rows)
                sample[i] = dict(rows[i], **change)
                with self.subTest(index=i), self.assertRaises(ValueError):
                    check_slopes(sample)
