"""Independent line-translation and source checks for Brown and Woodward."""

from math import cos, sin
import unittest

from .peak import ALLOWANCE, ZC, offsets, readings, upper_zero


class ResistanceAtZero(unittest.TestCase):
    def test_real_terminations_on_either_branch(self):
        self.assertAlmostEqual(upper_zero(ZC), ZC)
        self.assertAlmostEqual(upper_zero(800), 800)
        self.assertAlmostEqual(upper_zero(3), ZC**2 / 3)

    def test_invariant_under_lossless_line_translation(self):
        for z in (400 - 200j, 75 + 300j, 2 + 0.01j):
            for angle in (-1.3, 0.8, 2.2):
                a, b = cos(angle), 1j * sin(angle)
                translated = (z * a + ZC * b) / (a + z / ZC * b)
                self.assertAlmostEqual(upper_zero(translated), upper_zero(z))
                rho = abs((z - ZC) / (z + ZC))
                self.assertAlmostEqual(upper_zero(z), ZC * (1 + rho) / (1 - rho))

    def test_invalid_or_nonpassive_input(self):
        for bad in (0, 3j, -1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                upper_zero(bad)
        with self.assertRaises(ValueError):
            upper_zero(20 + 1j, -1)

    def test_sensitivity_records_are_individual_and_resolved(self):
        sample = dict(
            model="disk",
            diameter="1",
            height="159",
            R="200",
            X="-80",
            residual="1e-8",
            power_defect="-0.00001",
        )
        for damaged in (
            [sample, sample],
            [dict(sample, residual="0.1")],
            [dict(sample, power_defect="-0.1")],
            [dict(sample, R="nan")],
        ):
            with self.assertRaises(ValueError):
                offsets(damaged, {1: 160})

    def test_which_discrepancies_exceed_the_ceiling(self):
        lab, values, edges = readings()
        self.assertEqual(lab, {0.5: 980, 1: 860, 5: 360})
        for d, limit in lab.items():
            for model in ("nec2", "opennec", "ek", "gap", "plane", "disk"):
                wire = model in ("nec2", "opennec", "ek")
                exceeds = model == "disk" or (d == 5 if wire else d == 0.5)
                tests = [edges[model, d, -1], edges[model, d, 1], values[model, d, 1]]
                if (model, d, 2) in values:
                    tests.append(values[model, d, 2])
                for value in tests:
                    with self.subTest(d=d, model=model, result=value):
                        self.assertEqual(value > limit + ALLOWANCE, exceeds)
