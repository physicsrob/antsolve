"""Projection of unrounded solutions into NEC2DX unit 8 records."""

import unittest

import numpy as np

from necneo import Unsupported, parse_program, simulate
from necneo.plots import _complex, _decimal, plot_artifacts
from tests.test_plot_reference import CURRENT, DIPOLE, GAIN, GEOMETRY, RP, checked_inputs


def run_plots(deck):
    run = simulate(deck)
    return run, plot_artifacts(run.program, run.results)


def numeric(data):
    return np.array([list(map(float, line.split())) for line in data.splitlines()])


class PlotOutput(unittest.TestCase):
    def test_gnu_columns(self):
        self.assertEqual(_decimal(0), "   0.0000000000000000     ")
        self.assertEqual(_decimal(0.1), "  0.10000000000000001     ")
        self.assertEqual(_decimal(-0.09), "  -8.9999999999999997E-002")
        self.assertEqual(
            _complex(complex(0.09, -0.0001)),
            "  (8.99999999999999967E-002,-1.00000000000000005E-004)",
        )
        with self.assertRaises(ArithmeticError):
            _decimal(float("nan"))

    def test_open_is_distinct_from_writing_rows(self):
        _, files = run_plots(DIPOLE + "XQ\nEN\n")
        self.assertEqual(files, {})
        for body in (
            "XQ\nPL 1 2",
            "PL 3 1 0 4\n" + RP,
            "PT -1\n" + CURRENT,
            "PL 2 2 5 1\nNE 0 1 1 1 .11 .22 .33",
            "PL 4\nXQ",
            "PL 5\nXQ",
        ):
            with self.subTest(body=body):
                _, files = run_plots(DIPOLE + body.rstrip() + "\nEN\n")
                self.assertEqual(files, {"PLTDAT.NEC": b""})

    def test_conditional_geometry_and_nx_lifetime(self):
        a, files = run_plots(GEOMETRY + CURRENT + "NX\n" + DIPOLE + GAIN + "EN\n")
        self.assertEqual(set(files), {"PLTDAT.NEC", "fort.8"})
        rows = files["PLTDAT.NEC"].splitlines()
        self.assertEqual(list(map(len, rows)), [54] * 7 + [218] * 7 + [52] * 6)
        self.assertEqual(files["fort.8"].splitlines(), rows[7:14])
        self.assertEqual([r.execution.job for r in a.results], [1, 2])
        _, files = run_plots(DIPOLE + GAIN + "NX\n" + DIPOLE + RP + "EN\n")
        self.assertEqual(len(files["PLTDAT.NEC"].splitlines()), 6)

    def test_currents_every_solve_only(self):
        run, files = run_plots(DIPOLE + "PT 0 1 2 4\nPL 1 2\n" + RP + RP + "EN\n")
        self.assertIs(run.results[0].solution, run.results[1].solution)
        values = numeric(files["PLTDAT.NEC"])
        expected = run.results[0].solution.currents[1:4]
        self.assertEqual(values.shape, (3, 2))
        np.testing.assert_allclose(values[:, 0], abs(expected), rtol=1e-14)
        np.testing.assert_allclose(values[:, 1], np.angle(expected, deg=True), atol=2e-8)
        both, _ = run_plots(checked_inputs()["continued_ex"])
        self.assertEqual(len(both.results[0].solution.ports), 2)

    def test_near_field_polar_and_coordinate_order(self):
        run, files = run_plots(checked_inputs()["NH_2_4"])
        obs = run.results[0].observations[0]
        fields = numeric(files["PLTDAT.NEC"])
        self.assertEqual(fields.shape, (8, 7))
        np.testing.assert_array_equal(fields[:, 0], obs.points[:, 0])
        np.testing.assert_allclose(fields[:, 1::2], abs(obs.values), rtol=1e-14)
        np.testing.assert_allclose(fields[:, 2::2], np.angle(obs.values, deg=True), atol=2e-8)

    def test_fields_precede_gain_and_use_propagation_factor(self):
        run, files = run_plots(checked_inputs()["rp_2_1_3"])
        obs = run.results[0].observations[0]
        lines = files["PLTDAT.NEC"].splitlines()
        self.assertEqual(list(map(len, lines)), [78, 52] * 6)
        fields = numeric(b"\n".join(lines[::2]))
        gains = numeric(b"\n".join(lines[1::2]))
        np.testing.assert_array_equal(fields[:, 0], obs.points[:, 1])
        np.testing.assert_array_equal(gains[:, 0], obs.points[:, 1])
        np.testing.assert_allclose(gains[:, 1], obs.pattern.total_db, atol=1e-14)
        np.testing.assert_allclose(fields[:, 1], abs(obs.values[:, 0]) / 5.5, rtol=1e-14)
        np.testing.assert_allclose(
            fields[:, 2], np.angle(obs.values[:, 0], deg=True) - 180, atol=2e-8
        )

    def test_mixed_currents_are_cartesian(self):
        run, files = run_plots(checked_inputs()["patch_4"])
        rows = files["PLTDAT.NEC"].splitlines()
        self.assertEqual(list(map(len, rows)), [54] * 14 + [162] * 6)
        expected = run.results[0].solution.patch_currents[0]
        values = []
        for start in (0, 54, 108):
            parts = rows[14][start : start + 54].strip()[1:-1].split(b",")
            values.append(complex(*map(float, parts)))
        np.testing.assert_array_equal(values, expected)

    def test_dialect_and_unknown_selectors_fail_before_solving(self):
        for card in ("PL 1 3", "PL 2 2 2 4", "PL 3 2 4 1", "PL 4 1", "PL 3 1 0 3 .1"):
            with self.subTest(card=card), self.assertRaisesRegex(Unsupported, "line 5 .*PL"):
                parse_program(DIPOLE + card + "\nXQ\nEN\n")
        with self.assertRaisesRegex(Unsupported, "line 1 .*PL"):
            parse_program("PL\n", dialect="fixed-bz")
        with self.assertRaisesRegex(Unsupported, "geometry plot"):
            parse_program("GE  0    1\n", dialect="fixed-bz")
        with self.assertRaisesRegex(Unsupported, "unsupported GE"):
            parse_program(GEOMETRY.replace("GE 0 1", "GE 0 7") + "XQ\nEN\n")
