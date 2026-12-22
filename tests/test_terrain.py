"""Direct checks against two historical listings for conventional ground cards."""

import os
from pathlib import Path
import unittest

import torch

from compatibility.acceptance import compare
from compatibility.surface_reports import read_report
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate
from antsolve.kernels import Plan
from antsolve.model import Cliff, RadialScreen

STUDY = os.getenv("ANTSOLVE_STUDY")
ANTENNA = """CE Tilted dipole
GW 1 7 .11 .04 .08 .15 .04 .56 .001
GE 1
FR 0 1 0 0 299.8
"""
SOIL = "GN 0 0 0 0 13 .005"
SCREEN = "GN 0 32 0 0 13 .005 .3 .001"
STEP = "GD 0 0 0 0 4 .008 .26 .15"
DRIVE = "EX 0 1 4 0 1"


def rp(mode, option=1000):
    return f"RP {mode} 4 2 {option} 5 15 20 100"


def deck(*lines):
    return ANTENNA + "\n".join((*lines, "EN", ""))


def samples(run, kind):
    return [t.rows for t in read_report(run.listing).tables if t.kind == kind]


def gains(run):
    return [tuple(rows[i][4] for i in (0, 2, 7)) for rows in samples(run, "RP")]


class TerrainTests(unittest.TestCase):
    def test_screen_changes_matrix_and_both_near_fields(self):
        scans = [f"{key} 0 2 1 2 -.05 .1 .15 .45 0 .27" for key in ("NE", "NH")]
        run = simulate(deck(SCREEN, DRIVE, *scans, rp(0), rp(4)))
        self.assertEqual(run.results[0].execution.model.screen, RadialScreen(32, 0.3, 0.001))
        self.assertEqual(samples(run, "feed")[0][0][6:8], (84.0098, 3.1161))
        self.assertEqual(samples(run, "NE")[0][0][3:5], (1.7074, -94.83))
        self.assertEqual(samples(run, "NH")[0][0][3:5], (0.0025472, 136.36))
        self.assertEqual(gains(run), [(-20.82, -9.41, 0.46), (-16.28, -9.83, 0.44)])
        self.assertEqual(run.listing.count("RADIAL WIRE GROUND SCREEN"), 2)
        self.assertEqual(run.listing.count("MEDIUM UNDER SCREEN"), 1)
        self.assertTrue(all(r.solution is run.results[0].solution for r in run.results))

    def test_linear_circular_and_second_medium_replacement_reuse_the_solution(self):
        inline = simulate(deck(SOIL + " 4 .008 .26 .15", DRIVE, rp(2), rp(3)))
        gd = simulate(deck(SOIL, STEP, DRIVE, rp(2), rp(3)))
        self.assertEqual(gains(inline), [(-20.64, -3.96, 0.68), (-20.64, -3.96, 0.84)])
        self.assertEqual(gains(inline), gains(gd))
        result = simulate(
            deck(SOIL, DRIVE, rp(0), STEP, rp(2), "GD 0 0 0 0 6 .002 .29 -.15", rp(3))
        )
        self.assertEqual(samples(result, "feed")[0][0][6:8], (80.2402, 7.21168))
        self.assertEqual(
            gains(result), [(-20.64, -9.14, 0.68), (-20.64, -3.96, 0.68), (-20.64, -2.78, 1.0)]
        )
        self.assertTrue(all(r.solution is result.results[0].solution for r in result.results))

    def test_screen_takes_precedence_over_second_medium(self):
        for setup in [(SCREEN, STEP), (STEP, SCREEN)]:
            run = simulate(deck(*setup, DRIVE, rp(5), rp(6)))
            self.assertEqual(gains(run), [(-16.28, -4.55, 0.44), (-16.28, -4.55, 0.56)])
            self.assertEqual(run.listing.count("SECOND MEDIUM -"), 2)
            self.assertEqual(run.listing.count("RADIAL WIRE GROUND SCREEN"), 3)
        clipped = simulate(deck(SCREEN, STEP, DRIVE, "RP 6 5 2 1000 5 15 25 100"))
        self.assertEqual(len(samples(clipped, "RP")[0]), 8)

    def test_directive_normalized_and_ground_wave_tables(self):
        run = simulate(deck(SCREEN, STEP, DRIVE, rp(5, 1011), rp(6, 1500)))
        self.assertEqual(len(samples(run, "average")), 1)
        self.assertEqual(len(samples(run, "normalized")[0]), 8)
        self.assertTrue(compare(run.listing, run.listing).passed)
        norton = simulate(deck(SCREEN, DRIVE, "RP 1 3 2 0 1 0 .2 60 20"))
        self.assertEqual(samples(norton, "ground_wave")[0][0][3:5], (0.014247, 125.8))

    def test_perfect_first_medium_and_ground_contact(self):
        run = simulate(deck("GN 1", STEP, DRIVE, rp(2), rp(3)))
        self.assertEqual(gains(run), [(-15.96, -4.52, 2.75), (-15.96, -4.52, 0.58)])
        for ground, mode, expected in [
            (SCREEN, 4, (37.6424, 5.35008)),
            (SOIL, 0, (30.5018, -196.304)),
        ]:
            pole = f"CE Monopole\nGW 1 5 0 0 0 0 0 .24 .001\nGE 1\n{ground}\nEX 0 1 1 0 1\n{rp(mode)}\nEN\n"
            self.assertEqual(samples(simulate(pole), "feed")[0][0][6:8], expected)

    def test_missing_or_impossible_inputs_fail_before_execution(self):
        for lines in [
            (SCREEN, rp(5)),
            (SOIL, rp(3)),
            (SOIL, STEP, rp(4)),
            (SOIL, STEP, rp(7)),
            (STEP, SOIL, rp(2)),
            ("GN 0 -3 0 0 13 .005 .3 .001", rp(0)),
            ("GN 0 8 0 0 13 .005 .3 0", rp(0)),
            (SOIL, "GD 1 0 0 0 4 .008 .26 .15", rp(2)),
            (SOIL, "GD 0 0 0 0 0 .008 .26 .15", rp(2)),
        ]:
            with self.subTest(lines=lines), self.assertRaises(DeckError):
                parse_program(deck(DRIVE, *lines))
        with self.assertRaises(Unsupported):
            parse_program(deck(SCREEN.replace("GN 0", "GN 2"), DRIVE, rp(4)))

    def test_terrain_reader_checks_each_cliff_and_screen(self):
        text = simulate(deck(SCREEN, STEP, DRIVE, rp(5), rp(6))).listing
        self.assertTrue(compare(text, text).passed)
        for a, b in [
            ("LINEAR CLIFF", "CIRCLE CLIFF"),
            ("CIRCLE CLIFF", "LINEAR CLIFF"),
            ("FAR FIELD GROUND PARAMETERS", "UNRELATED GROUND PARAMETERS"),
            ("WIRE RADIUS=", "WIRE LENGTH="),
            ("32 WIRES", " 0 WIRES"),
            ("SECOND MEDIUM -", "OTHER MEDIUM  -"),
        ]:
            with self.subTest(a=a):
                altered = text.replace(a, b)
                self.assertNotEqual(altered, text)
                self.assertFalse(compare(altered, altered).passed)
        self.assertFalse(compare(text, text.replace("0.26 METERS", "0.22 METERS")).layout)

    def test_inactive_rp4_reports_zero_wires_and_has_no_image_term(self):
        for prefix, expected in (
            ((), RadialScreen(0, 0, 0)),
            ((SCREEN, "GN -1"), RadialScreen(0, 0.3, 0.001)),
        ):
            with self.subTest(prefix=prefix):
                run = simulate(deck(*prefix, DRIVE, rp(4), SCREEN))
                (result,) = run.results
                self.assertIsNone(result.execution.model.screen)
                self.assertEqual(result.execution.requests[0].report_screen, expected)
                self.assertEqual(gains(run), gains(simulate(deck(DRIVE, rp(0)))))
                self.assertIn("    0 WIRES", run.listing)
                self.assertTrue(compare(run.listing, run.listing).passed)
                altered = run.listing.replace("    0 WIRES", "    1 WIRES")
                self.assertFalse(compare(altered, altered).passed)

    def test_differentiable_segment_weights_and_batch(self):
        (event,) = parse_program(deck(SCREEN, STEP, DRIVE, rp(5))).executions
        plan = Plan(event.model)
        (grid,) = event.requests
        self.assertEqual(grid.cliff, Cliff(4, 0.008, 0.26, 0.15))
        angles = ([0.15, 0.69], [0.4, 1.2])

        def solve(delta, frequency=None):
            geometry = plan.geometry(
                frequency=frequency, ends=plan.ends + delta * plan.alg.arr([1.0, 0.0, 0.0])
            )
            *_, currents = plan.solve(geometry, tile=3)
            e, _ = plan.field(geometry, currents, *angles, mode=5, cliff=grid.cliff)
            return e.abs().square().sum(dim=-1)

        x = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        value = solve(x)
        (gradient,) = torch.autograd.grad(value, x)
        h = 1.0e-6
        torch.testing.assert_close(gradient, (solve(h) - solve(-h)) / (2 * h), atol=1e-8, rtol=1e-5)
        batch = solve(0.0, [299.8e6, 285.0e6])
        torch.testing.assert_close(batch[0], value)
        torch.testing.assert_close(batch[1], solve(0.0, 285.0e6))

    @unittest.skipUnless(STUDY, "requires the original NEC2DX contract probes")
    def test_archived_horizontal_dipole_contracts(self):
        for name in (
            "ground2",
            "ground3",
            "ground4",
            "ground5",
            "ground6",
            "cliff_inline",
            "signed_soil",
        ):
            with self.subTest(name=name):
                ref = Path(STUDY) / "contracts" / "nec2dx" / name
                result = simulate((ref / "case.nec").read_bytes())
                score = compare((ref / "case.out").read_text("ascii"), result.listing)
                self.assertTrue(score.passed, score.note)
