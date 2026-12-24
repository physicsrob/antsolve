"""Exercise jobs with no field rows, geometry-only output and spherical grids."""

import math
import unittest
from unittest.mock import patch

import numpy as np

from tests.fixtures.cards import record
from tests.reference.surfaces import read_report
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate

WIRE = "CE\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\n"
PATCH = "CE\nSP 0 1 0 0 0 .1 0 0\nSC 0 0 .1 .1 0\nGE\n"
FEED = "EX 0 1 4 0 1\n"

# Pinned NEC2DX controls. Each entry gives the cards, plot rows and bytes.
PLOT_CASES = {
    "electric_blank": ("PL 2 2 4 1\nNE\n", 0, 0),
    "magnetic_blank": ("PL 2 2 4 1\nNH 1 2 0 2\n", 0, 0),
    "electric_one": ("PL 2 2 4 1\nNE 0 1 1 1 .1 0 0\n", 1, 183),
    "average_only": ("PL 3 1 0 3\nRP 0 3 2 2 0 0 45 90\n", 0, 0),
    "normalized_only": ("PL 3 1 1 3\nRP 0 3 2 1502 0 0 45 90\n", 0, 0),
    "single_cut": ("PL 3 1 0 3\nRP 0 3 1 2 0 0 45 90\n", 3, 159),
    "average": ("PL 3 1 0 3\nRP 0 3 2 1 0 0 45 90\n", 6, 318),
}


def _plot_decks():
    cases = {
        name: (WIRE + FEED + cards + "EN\n").encode("ascii")
        for name, (cards, _, _) in PLOT_CASES.items()
    }
    return cases


class ListingControls(unittest.TestCase):
    def test_geometry_only_and_geometry_file_without_a_matrix(self):
        deck = WIRE.replace("GE", "GE 0 1") + "NX\n" + PATCH + "EN\n"
        with patch("antsolve.backend.prepare", side_effect=AssertionError("unrequested solve")):
            run = simulate(deck)
            self.assertEqual(run.actions, ())
            self.assertEqual(len(run.artifacts["fort.8"].splitlines()), 7)
            self.assertNotIn("FREQUENCY=", run.listing)
            self.assertNotIn("MATRIX TIMING", run.listing)
        report = read_report(run.listing)
        self.assertEqual(report.geometry_only_jobs, {1, 2})
        self.assertEqual([(t.job, t.kind) for t in report.tables], [(1, "segment"), (2, "patch")])

    def test_jobs_without_a_solve_do_not_shift_later_drives(self):
        deck = PATCH + "NX\n" + WIRE + FEED + "XQ\nNX\n" + WIRE + "EN\n"
        run = simulate(deck)
        (result,) = run.results
        self.assertEqual(result.execution.job, 2)
        self.assertEqual([m.n for m in run.program.structures], [0, 7, 7])
        self.assertIs(run.program.structures[1].wires, result.execution.model.wires)
        self.assertEqual(read_report(run.listing).geometry_only_jobs, {1, 3})
        for bad in ("CE\nGE\nEN\n", WIRE + "NX\n", WIRE + "XQ\nEN\n", WIRE + "EN\nEN\n"):
            with self.subTest(bad=bad), self.assertRaises(DeckError):
                parse_program(bad)

    def test_declaration_limits_apply_even_without_a_trigger(self):
        geometry = ["GW 1 7 0 0 -.25 0 0 .25 .001", "GW 2 7 .12 0 -.225 .12 0 .225 .001", "GE"]
        pair = ["NT 1 3 2 3 .01 0 -.01 0 .01 0", "TL 1 3 2 3 50 .3"]
        for name, cards in (("load", ["LD 4 1 4 4 10"] * 31), ("network", pair * 15 + pair[1:])):
            lines = ["CE"] + [record(row, True) for row in (*geometry, *cards)] + ["EN", ""]
            data = "\n".join(lines).encode("ascii")
            with self.subTest(name=name), self.assertRaisesRegex(Unsupported, "exceeds 30"):
                parse_program(data, dialect="fixed-bz")
            lines = data.splitlines(keepends=True)
            limit = b"".join(lines[:-2] + lines[-1:])
            self.assertEqual(parse_program(limit, dialect="fixed-bz").executions, ())
        load = "LD 4 1 4 4 10\n"
        self.assertEqual(parse_program(WIRE + load * 31 + "EN\n").executions, ())

    def test_spherical_near_fields_retain_xyz_and_fast_radius(self):
        angles = "1 2 2 2 .3 15 45 .1 10 15"
        run = simulate(WIRE + FEED + f"NE {angles}\nNH {angles}\nEN\n")
        expected = [
            (r * math.sin(t) * math.cos(p), r * math.sin(t) * math.sin(p), r * math.cos(t))
            for t in map(math.radians, (45, 60))
            for p in map(math.radians, (15, 25))
            for r in (0.3, 0.4)
        ]
        for kind, result in zip(("NE", "NH"), run.results, strict=True):
            (obs,) = result.observations
            self.assertEqual((obs.grid.kind, obs.grid.mode), (kind, 1))
            np.testing.assert_allclose(obs.points, expected, rtol=1e-10)
            point = " ".join(map(str, expected[0]))
            cart = simulate(WIRE + FEED + f"{kind} 0 1 1 1 {point}\nEN\n")
            np.testing.assert_allclose(
                obs.values[0], cart.results[0].observations[0].values[0], rtol=1e-9
            )

    def test_empty_near_headers_require_zero_counts(self):
        run = simulate(WIRE + FEED + "NE\nNH 1 2 0 2\nEN\n")
        self.assertIs(run.results[0].solution, run.results[1].solution)
        for result in run.results:
            (obs,) = result.observations
            self.assertEqual(obs.points.shape, (0, 3))
            self.assertEqual(obs.values.shape, (0, 3))
        tables = [t for t in read_report(run.listing).tables if t.kind in ("NE", "NH")]
        self.assertEqual(
            [(t.kind, t.rows, t.width) for t in tables], [("NE", (), 0), ("NH", (), 0)]
        )
        self.assertIn("NH   1     2     0", run.listing)
        with self.assertRaises(DeckError):
            parse_program(WIRE + FEED + "NE 0 1 -1 1\nEN\n")

    def test_average_only_retains_samples_and_requires_an_average(self):
        deck = WIRE + FEED + "RP 0 3 2 2 0 0 45 90\nEN\n"
        run = simulate(deck)
        (obs,) = run.results[0].observations
        self.assertEqual(obs.values.shape, (6, 2))
        self.assertAlmostEqual(obs.pattern.average_gain, 0.971059, places=6)
        rp, avg = read_report(run.listing).tables[-2:]
        self.assertEqual((rp.kind, rp.rows, avg.kind), ("RP", (), "average"))
        self.assertEqual(avg.rows, ((0.971059, 0.5),))
        self.assertEqual(run.listing.count("AVERAGE POWER GAIN"), 1)
        cut = simulate(deck.replace("3 2 2", "3 1 2"))
        self.assertNotIn("AVERAGE POWER GAIN", cut.listing)
        self.assertEqual(len(read_report(cut.listing).tables[-1].rows), 3)
        normalized = simulate(deck.replace("3 2 2", "3 2 1502"))
        self.assertEqual(len(read_report(normalized.listing).tables[-1].rows), 6)

    def test_plot_output_with_and_without_printed_samples(self):
        for name, data in _plot_decks().items():
            with self.subTest(name=name):
                run = simulate(data)
                _, rows, size = PLOT_CASES[name]
                self.assertEqual(set(run.artifacts), {"PLTDAT.NEC"})
                blob = run.artifacts["PLTDAT.NEC"]
                self.assertEqual((len(blob.splitlines()), len(blob)), (rows, size))

    def test_normalized_capacity_follows_dialect(self):
        fixed = (
            "CE\nGW  1    7     -0.25        0.        0.      0.25        0.        0.     0.001\n"
            "GE\nEX  0    1    4    0        1.\n"
            "RP  0 1201    1 1500       70.        0.      0.01\nEN\n"
        )
        with self.assertRaisesRegex(Unsupported, "1200"):
            parse_program(fixed, dialect="fixed-bz")
        parse_program(fixed.replace("1201", "1200"), dialect="fixed-bz")
        deck = WIRE + FEED + "RP 0 20000 1 1500 20 0 .001\nEN\n"
        parse_program(deck)
        with self.assertRaisesRegex(Unsupported, "20000"):
            parse_program(deck.replace("20000", "20001"))

    def test_incident_default_frequency_and_grid_must_match_echo(self):
        deck = WIRE + "EX 2 1 1 0 45 0 15 0 0 .5\nNE 1 2 2 2 .3 15 45 .1 10 15\nEN\n"
        run = simulate(deck)
        self.assertIn("2.9980E+02 MHZ", run.listing)
        self.assertIn("0.2049", run.listing)
