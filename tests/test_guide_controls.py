"""End-to-end public deck tests for report controls and trigger boundaries."""

import math
import unittest

import numpy as np

from compatibility.acceptance import compare
from compatibility.surface_reports import read_report
from antsolve import Unsupported, parse_program
from antsolve.compat import simulate
from tests.test_incident import PUBLIC

DIPOLE = "CE Uniform dipole\nGW 1 7 0 0 -.2 0 0 .2 .001\nGE\n"


class GuideSummaries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manual = simulate((PUBLIC / "guide01-04.nec").read_bytes())
        cls.array = simulate((PUBLIC / "guide05.nec").read_bytes())

    def test_four_jobs_preserve_operator_and_source_identity(self):
        run = self.manual
        self.assertEqual([r.execution.job for r in run.results], [1] * 2 + [2] * 4 + [3] * 13 + [4])
        self.assertEqual(sum(r.execution.matrix_setup for r in run.results), 9)
        self.assertEqual(sum(r.execution.new_solution for r in run.results), 19)
        self.assertIs(run.results[7].solution, run.results[8].solution)
        self.assertEqual(run.results[8].observations[0].grid.mode, 1)
        self.assertEqual(run.results[-1].execution.source_kind, 0)
        self.assertAlmostEqual(run.results[-1].impedances[0], 180.727 + 217.654j, delta=0.0006)
        self.assertTrue(compare(run.listing, run.listing).passed)

    def test_sweep_is_reported_once_at_final_frequency(self):
        run = self.manual
        sweeps = [r.impedance_sweep for r in run.results if r.impedance_sweep]
        (sweep,) = sweeps
        self.assertIs(sweep, run.results[4].impedance_sweep)
        self.assertEqual(sweep.frequencies_mhz, (200, 250, 300))
        self.assertEqual((sweep.segment, sweep.reference_ohm), (5, 50))
        np.testing.assert_allclose(
            sweep.normalized,
            [0.531523 - 12.6412j, 0.942862 - 5.44744j, 1.61102 + 0.914289j],
            rtol=5e-6,
        )
        result = run.results[2]
        (port,) = result.solution.ports
        self.assertEqual(result.execution.source_kind, 5)
        self.assertAlmostEqual(port.current, 6.64061e-5 + 1.57934e-3j, delta=5.1e-9)
        self.assertGreater(abs(port.current - result.solution.currents[4]), 1e-4)
        self.assertEqual(run.listing.count("     0 *   5"), 4)
        self.assertEqual(run.listing.count("INPUT IMPEDANCE DATA"), 1)
        self.assertIn("\n    ALL ", run.render(layout="nec1981"))
        self.assertIn("\n     ALL ", run.listing)

    def test_voltage_sweep_automatic_scale_and_limit(self):
        wire = DIPOLE + "FR 0 4 0 0 200 10\nEX 0 1 4 1 1\nXQ\nEN\n"
        run = simulate(wire)
        sweep = run.results[-1].impedance_sweep
        self.assertAlmostEqual(sweep.reference_ohm, max(abs(r.impedances[0]) for r in run.results))
        self.assertTrue(compare(run.listing, run.listing).passed)
        with self.assertRaisesRegex(Unsupported, "40 frequencies"):
            parse_program(wire.replace("FR 0 4 ", "FR 0 41 "))
        ordinary = wire.replace("FR 0 4 ", "FR 0 41 ").replace("EX 0 1 4 1", "EX 0 1 4 0")
        self.assertEqual(len(parse_program(ordinary).executions), 41)

    def test_receiving_pattern_and_changed_input_detection(self):
        run = self.manual
        sample = run.results[18].receiving
        self.assertEqual(sample.segment, 5)
        self.assertEqual([w.theta for w in sample.waves], list(range(0, 100, 10)))
        self.assertAlmostEqual(sample.reference_a, 0.032766, delta=5.1e-7)
        np.testing.assert_allclose(sample.normalized[6:9], [0.76476, 1, 0.90201], rtol=5e-6)
        self.assertEqual(sample.currents, tuple(r.solution.currents[4] for r in run.results[9:19]))
        self.assertEqual(run.listing.count("NORMALIZED RECEIVING PATTERN"), 1)
        for old, new in [
            ("     0 *   5", "     0     5"),
            ("3.2766E-02", "3.3766E-02"),
            ("-149.63", "-149.03"),
            ("1.9016E-01", "1.8016E-01"),
            ("5.31523E-01", "5.41523E-01"),
        ]:
            with self.subTest(field=old):
                changed = run.listing.replace(old, new, 1)
                self.assertNotEqual(changed, run.listing)
                self.assertFalse(compare(run.listing, changed).passed)

    def test_receiving_grid_both_polarizations(self):
        for mode, label, ratio, peak in (
            (1, "LINEAR", 0, 0.00033016),
            (2, "RIGHT ", 0.5, 0.00033558),
            (3, "LEFT  ", 0.5, 0.00033558),
        ):
            deck = (
                DIPOLE
                + f"FR 0 1 0 0 200\nEX {mode} 3 2 0 10 30 20 20 10 {ratio}\nPT 2 1 4 4\nXQ\nEN\n"
            )
            run = simulate(deck)
            self.assertEqual(run.listing.count("TYPE -" + label + "\n"), 2)
            self.assertEqual(run.listing.count("MATRIX TIMING"), 1)
            self.assertAlmostEqual(run.results[-1].receiving.reference_a, peak, delta=5.1e-9)
            self.assertTrue(compare(run.listing, run.listing).passed)
            self.assertFalse(
                compare(run.listing, run.listing.replace("   30.00 ", "   31.00 ", 1)).passed
            )

    def test_array_diagnostic_and_directive_normalization(self):
        run = self.array
        (result,) = run.results
        (obs,) = result.observations
        self.assertEqual(len(result.solution.networks), 11)
        self.assertEqual((obs.grid.normalization, obs.grid.directive), (1, True))
        self.assertAlmostEqual(obs.pattern.normalization_db, 9.75, delta=0.0051)
        self.assertEqual(len(obs.pattern.normalized_db), 37)
        self.assertFalse(obs.pattern.normalized_db.flags.writeable)
        self.assertAlmostEqual(obs.pattern.normalized_db[-1], -28.10, delta=0.0051)
        self.assertAlmostEqual(result.solution.radiated, 0.010762, delta=5.1e-7)
        self.assertAlmostEqual(result.impedances[0], 42.3251 - 0.448449j, delta=5.1e-5)
        table = next(t for t in read_report(run.listing).tables if t.kind == "asymmetry")
        self.assertEqual(table.rows, ((65, 23, 0.01073, 0.005722),))
        for value, bad in (
            ("1.073E-02", "1.173E-02"),
            ("-28.10", "-28.13"),
            ("9.75 DB", "9.78 DB"),
        ):
            changed = run.listing.replace(value, bad, 1)
            self.assertNotEqual(changed, run.listing)
            self.assertFalse(compare(run.listing, changed).passed)

    def test_directivity_keeps_average_gain_on_input_power(self):
        deck = (
            DIPOLE
            + "LD 4 1 4 4 25 0\nEX 0 1 4\nRP 0 5 3 1501 20 0 30 90\nRP 0 5 3 1511 20 0 30 90\nEN\n"
        )
        a, b = simulate(deck).results
        self.assertIs(a.solution, b.solution)
        power, directive = [r.observations[0].pattern for r in (a, b)]
        offset = 10 * math.log10(a.solution.accepted / a.solution.radiated)
        self.assertGreater(offset, 1.0)
        np.testing.assert_allclose(directive.total_db - power.total_db, offset)
        self.assertEqual(power.average_gain, directive.average_gain)
        self.assertAlmostEqual(directive.normalization_db - power.normalization_db, offset)
        np.testing.assert_allclose(power.normalized_db, directive.normalized_db, atol=1e-13)

    def test_explicit_negative_normalization_and_short_final_group(self):
        for count in (1, 2, 3, 4, 5, 8):
            run = simulate(DIPOLE + f"EX 0 1 4\nRP 0 {count} 1 1500 20 10 5 0 0 -3.5\nEN\n")
            data = run.results[0].observations[0].pattern
            self.assertEqual(data.normalization_db, -3.5)
            np.testing.assert_allclose(data.normalized_db, data.total_db + 3.5)
            self.assertEqual(len(read_report(run.listing).tables[-1].rows), count)
            self.assertTrue(compare(run.listing, run.listing).passed)

    def test_reuse_incidence_after_an_operator_change(self):
        deck = (
            DIPOLE
            + "FR 0 1 0 0 149.9\nPT 2 1 4 0\nEX 1 1 1 0 30 10 10\nXQ\nFR 0 1 0 0 175\nXQ\nEN\n"
        )
        run = simulate(deck)
        self.assertTrue(compare(run.listing, run.listing).passed)
        a, b = run.results
        self.assertEqual(a.execution.incident, b.execution.incident)
        self.assertNotEqual(a.receiving.reference_a, b.receiving.reference_a)

    def test_explicit_incidence_supersedes_retained_after_fr_or_gn(self):
        wire = DIPOLE.replace("-.2 0 0 .2", ".3 0 0 .7")
        for change in ("FR 0 1 0 0 175", "GN 0 0 0 0 13 .005"):
            deck = (
                wire
                + "FR 0 1 0 0 149.9\nPT 2 1 4 0\nEX 1 3 2 0 20 25 10 15 20\nXQ\n"
                + change
                + "\nEX 3 4 1 0 40 10 5 10 0 .4\nXQ\nEN\n"
            )
            run = simulate(deck)
            self.assertEqual([len(r.receiving.waves) for r in run.results if r.receiving], [6, 4])
            self.assertTrue(compare(run.listing, run.listing).passed)
            with self.assertRaises(ValueError):
                read_report(run.listing.replace("TYPE -LEFT  ", "TYPE -RIGHT "))

    def test_plain_xq_among_receiving_and_voltage_drives(self):
        wave = "EX 1 1 1 0 30 10 10\nXQ\n"
        receive = "PT 2 1 4 0\nEX 3 1 1 0 80 20 30 5 4 .3\nXQ\n"
        for cards in (
            wave,
            wave + receive,
            receive + "PT 0 1 4 0\n" + wave,
            wave + "EX 0 1 4 0 .7\nRP 0 4 2 0 15 20 18 70\n",
            wave + "EX 0 1 4 0 .7\nRP 0 4 2 1511 15 20 18 70\n",
        ):
            with self.subTest(cards=cards):
                run = simulate(DIPOLE + "FR 0 1 0 0 149.9\n" + cards + "EN\n")
                self.assertTrue(compare(run.listing, run.listing).passed)
                with self.assertRaises(ValueError):
                    read_report(run.listing.replace("THETA=  30.00", "THETA=  30.01"))
                row = next(s for s in run.listing.splitlines() if s.startswith("     4    1  "))
                with self.assertRaises(ValueError):
                    read_report(run.listing.replace(row + "\n", "", 1))

    def test_pending_ex_cannot_apply_new_normalization_to_old_fields(self):
        for source in ("EX 0 1 4 0 .7", "EX 1 1 1 0 30 10 10"):
            with (
                self.subTest(source=source),
                self.assertRaisesRegex(Unsupported, "open excitation group"),
            ):
                parse_program(
                    DIPOLE
                    + source
                    + "\nXQ 1\nEX 3 1 1 0 80 20 30 5 4 .3\nRP 0 4 2 0 15 20 18 70\nEN\n"
                )

    def test_decline_unverified_sweeps_before_solving(self):
        for cards in (
            "PT 2 1 4 0\nEX 1 4 0 0 10 20 20 15\nXQ",
            "EX 5 1 1\nXQ",
            "EK\nEX 5 1 4\nXQ",
            "EX 5 1 4\nEX 0 1 3\nXQ",
            "EX 1 201 1 0 0 0 0 .1\nPT 2 1 4 4\nXQ",
            "EX 0 1 4\nRP 0 20001 1 1500 0 0 .001 0",
        ):
            with self.subTest(cards=cards), self.assertRaises(Unsupported):
                parse_program(DIPOLE + cards + "\nEN\n")
