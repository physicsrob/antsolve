"""A NEC listing can claim 100% efficiency even when the far integral disagrees."""

import unittest
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np

from antsolve import NEC2, DefaultSolver, Grid, Observation, diagnostics
from antsolve.kernels import NEC2 as conventions
from antsolve.solvers._pattern_power import _intensity, _watts
from tests.fixtures import FIXTURES

HERE = Path(__file__).resolve().parents[1]
SHORT = """CE Reference in free space
GW 1 9 0 0 -.24 0 0 .24 .001
GE
FR 0 1 0 0 300
LD 4 1 5 5 10
EX 0 1 5 0 1
RP 0 19 36 1010 0 15 10 10 250
EN
"""


class AngularRule(unittest.TestCase):
    def test_integrates_a_known_pattern_and_nonzero_azimuth_modes(self):
        # |rE|²/(2η) = sin²θ (1 + cos²φ) + cos²θ. The full-sphere
        # integral is 16π/3. The two components are in quadrature.
        for upper in (False, True):
            for step in (1, -1):
                for duplicate in (0, 1):
                    end = 90 if upper else 180
                    start = 0 if step > 0 else end
                    grid = Grid(
                        "RP",
                        (13, 24 + duplicate),
                        (start, 15),
                        (step * end / 12, step * 15),
                        above_ground=upper,
                    )
                    points = np.array(list(grid.samples()))
                    t, p = np.radians(points.T)
                    field = np.column_stack((np.ones_like(t) * 1j, np.sin(t) * np.cos(p)))
                    values = np.sqrt(2 * conventions.eta) * field
                    flux = _intensity(Observation(grid, points, values), upper)
                    self.assertEqual(flux.shape, (24, 13))
                    self.assertAlmostEqual(
                        _watts(flux, upper), (8 if upper else 16) * pi / 3, places=11
                    )
                    self.assertAlmostEqual(
                        _watts(flux[::2, ::2], upper), (8 if upper else 16) * pi / 3, places=11
                    )

    def test_odd_interval_count_and_clipping(self):
        for step, nt, upper in ((180 / 15, 16, False), (90 / 15, 31, True)):
            grid = Grid("RP", (nt, 19), (0.0, 21), (step, 20), above_ground=upper)
            points = np.array(list(grid.samples()))
            values = np.full_like(points, np.sqrt(conventions.eta), dtype=np.complex128)
            flux = _intensity(Observation(grid, points, values), upper)
            self.assertAlmostEqual(_watts(flux, upper), (2 if upper else 4) * pi, places=12)


class DeckPower(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        (cls.result,) = DefaultSolver().simulate(SHORT).results

    def test_raw_complex_fields_ignore_range_and_directive_normalization(self):
        result = self.result
        original = diagnostics.pattern_power(result)
        self.assertGreater(original.dissipated_w, 0)
        self.assertIsNone(original.excess_w)
        self.assertFalse(original.sky_only or original.nonpositive_input)
        self.assertEqual(original.intervals, (18, 36))
        self.assertEqual(original.coarse_intervals, (9, 18))
        # The wire equation tests a line source a radius away. For a
        # collinear dipole that contributes one azimuthal phase average
        # to real work. The independently projected line field has none.
        # Check the difference instead of assuming both definitions agree.
        (rp,) = result.observations
        ka = conventions.two_pi * 0.001 / result.solution.geometry.wavelength
        offsets = np.cos(np.arange(12) * (2 * pi / 12))
        theta = np.linspace(0, pi, 19)
        phase = np.cos(ka * np.sin(theta)[:, None] * offsets).mean(axis=1)
        reaction_w = _watts(_intensity(rp, False) * phase, False)
        self.assertAlmostEqual(reaction_w + original.dissipated_w, original.accepted_w, delta=1e-12)
        self.assertAlmostEqual(original.residual_w / original.radiated_w, 8.10658e-6, delta=1e-10)
        self.assertLess(abs(original.quadrature_change_w), 1e-6 * original.accepted_w)
        self.assertTrue(rp.grid.directive)
        twice = replace(result, observations=(rp, replace(rp, values=2j * rp.values)))
        self.assertAlmostEqual(
            diagnostics.pattern_power(twice, observation=1).radiated_w, 4 * original.radiated_w
        )
        active = replace(
            result,
            solution=replace(result.solution, accepted=-original.accepted_w, network_loss=1.0),
        )
        budget = diagnostics.pattern_power(active)
        self.assertTrue(budget.nonpositive_input)
        self.assertAlmostEqual(budget.dissipated_w, original.dissipated_w + 1.0)
        self.assertGreater(budget.residual_w, 1.0)

    def test_incomplete_or_unrelated_fields_are_rejected(self):
        result = self.result
        (rp,) = result.observations
        for args, why in [
            (dict(grid=replace(rp.grid, kind="NE")), "RP 0"),
            (dict(grid=replace(rp.grid, mode=2)), "RP 0"),
            (dict(points=rp.points + [2, 0]), "theta"),
            (dict(points=rp.points * [1, 0.5]), "phi"),
            (dict(points=rp.points[:-1]), "full RP"),
            (dict(points=rp.points[:0], values=rp.values[:0]), "full RP"),
            (dict(points=rp.points * [1, 0]), "phi"),
            (dict(values=np.full_like(rp.values, np.nan)), "nonfinite"),
        ]:
            with self.subTest(why=why), self.assertRaisesRegex(ValueError, why):
                diagnostics.pattern_power(replace(result, observations=(replace(rp, **args),)))
        for k in (-1, 1, False):
            with self.assertRaisesRegex(ValueError, "index"):
                diagnostics.pattern_power(result, observation=k)
        with self.assertRaisesRegex(ValueError, "receiving"):
            diagnostics.pattern_power(
                replace(result, solution=replace(result.solution, accepted=None))
            )

    def test_doublet_on_both_solvers_without_changing_the_requested_report(self):
        deck = (FIXTURES / "free" / "doublet.nec").read_text()
        # Use fewer directions than the large published listing.
        deck = deck.replace("91 181 1002 0.0 0.0 2.0 2.0", "31 61 1002 0.0 0.0 6.0 6.0")
        for solver, expected in [(DefaultSolver(), 1.0), (NEC2(), 1.62067)]:
            with self.subTest(solver=solver):
                run = solver.simulate(deck)
                (result,) = run.results
                listing = run.listing
                check = diagnostics.pattern_power(result)
                self.assertAlmostEqual(check.radiated_w / check.accepted_w, expected, places=4)
                self.assertEqual(result.solution.radiated, check.accepted_w)
                self.assertEqual(run.listing, listing)

    def test_only_a_one_sided_check_on_soil(self):
        deck = SHORT.replace("-.24 0 0 .24", ".1 0 0 .58").replace(
            "GE\n", "GE 1\nGN 0 0 0 0 13 .005\n"
        )
        for over_soil, ground in ((True, "GN 0 0 0 0 13 .005"), (False, "GN 1")):
            case = deck.replace("GN 0 0 0 0 13 .005", ground)
            (result,) = DefaultSolver().simulate(case).results
            check = diagnostics.pattern_power(result)
            self.assertEqual(check.intervals, (9, 36))
            self.assertEqual(check.sky_only, over_soil)
            if over_soil:
                self.assertIsNone(check.residual_w)
                self.assertLess(check.excess_w, 0)
            else:
                self.assertIsNone(check.excess_w)
                self.assertLess(abs(check.residual_w), 1e-4 * check.accepted_w)
