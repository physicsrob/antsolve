"""Resolved wire spans must describe one circuit before Antsolve adds any cuts."""

import unittest
from unittest.mock import patch
import warnings

import antsolve


def deck(wires, count=1):
    return f"CE\n{wires}\nGE\nFR 0 {count} 0 0 300 1\nEX 0 1 1 0 1\nXQ\nEN\n"


ARM = "GW 1 11 -.25 0 0 .25 0 0 .001"
TAP = "GW 2 5 0 0 0 0 .22 0 .001"


class WireContacts(unittest.TestCase):
    def test_duplicates_rejected_before_assembly(self):
        for copy in (
            "GW 2 12 -.25 0 0 .25 0 0 .001",
            "GW 2 12 .25 0 0 -.25 0 0 .001",
            "GW 2 7 -.25 0 0 .02 0 0 .001",
            "GW 2 9 .4 0 0 .08 0 0 .002",
        ):
            with (
                self.subTest(copy=copy),
                patch.object(antsolve.DefaultSolver, "prepare", side_effect=AssertionError),
                self.assertWarns(antsolve.AccuracyWarning),
                self.assertRaisesRegex(antsolve.Unsupported, r"spans 1 and 2 duplicate .* m"),
            ):
                antsolve.simulate(deck(f"{ARM}\n{copy}"))

    def test_translated_diagonal_partial_overlap_in_later_job(self):
        # The spans overlap by half their length. They share no endpoint.
        # Translation changes the precision of their input coordinates.
        a = "GW 1 3 1000 1000 1000 1000.3 1000.2 1000.5 .001"
        b = "GW 2 5 1000.15 1000.1 1000.25 1000.45 1000.3 1000.75 .001"
        data = deck(ARM).replace("EN\n", "NX\n") + deck(f"{a}\n{b}")
        with (
            patch.object(antsolve.DefaultSolver, "prepare", side_effect=AssertionError),
            self.assertWarns(antsolve.AccuracyWarning),
            self.assertRaisesRegex(antsolve.Unsupported, r"spans 1 and 2 duplicate .*1000\.15"),
        ):
            next(antsolve.execute(antsolve.parse_program(data)))

    def test_tap_and_crossing_warn_without_welding(self):
        for branch in (TAP, "GW 2 5 0 -.22 0 0 .22 0 .001"):
            data = deck(f"{ARM}\n{branch}", count=2)
            with warnings.catch_warnings(record=True) as notes:
                warnings.simplefilter("always", antsolve.AccuracyWarning)
                run = antsolve.simulate(data)
            alerts = [w for w in notes if issubclass(w.category, antsolve.AccuracyWarning)]
            self.assertEqual(len(alerts), 1)
            self.assertRegex(str(alerts[0].message), r"spans 1 and 2.*\(0, 0, 0\) m.*joint")
            self.assertEqual(len(run.results), 2)
            self.assertEqual([w.n for w in run.results[0].execution.model.wires], [11, 5])
            with warnings.catch_warnings():
                warnings.simplefilter("error", antsolve.AccuracyWarning)
                antsolve.compat.simulate(data)

    def test_oblique_axes_meet_or_miss(self):
        a = "GW 1 7 -.2 -.15 -.09 .2 .15 .09 .001"
        b = "GW 2 5 .11 -.19 -.03 -.11 .19 .03 .001"
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "spans 1 and 2.*joint"):
            antsolve.simulate(deck(f"{a}\n{b}"))
        # The projected lines still cross and all three box extents overlap.
        # Raising one wire by 1 cm clears the other wire.
        raised = b.replace("-.03", "-.02").replace(" .03", " .04")
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            antsolve.simulate(deck(f"{a}\n{raised}"))

    def test_shallow_oblique_crossing_at_origin(self):
        # Two independent line parameters lose precision along nearly
        # parallel axes even though the actual separation is zero.
        a = "GW 1 7 -.1 -.2 -.3 .1 .2 .3 .001"
        b = "GW 2 9 -.15 -.300000003 -.45 .11 .2200000022 .33 .001"
        with (
            warnings.catch_warnings(),
            self.assertRaisesRegex(antsolve.AccuracyWarning, "spans 1 and 2.*joint"),
        ):
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            antsolve.simulate(deck(f"{a}\n{b}"))

    def test_resolved_tap_bend_and_bridge_are_connected(self):
        short = "GW 2 1 .25 0 0 .25 .0006 0 .001"
        for wires in (
            f"{ARM.replace('1 11', '1 10')}\n{TAP}",
            f"{ARM}\nGW 2 5 .25 0 0 .25 .25 0 .001",
            f"{ARM}\n{short}\nGW 3 9 .25 .0006 0 .5 .1 0 .001",
        ):
            with self.subTest(wires=wires), warnings.catch_warnings():
                warnings.simplefilter("error", antsolve.AccuracyWarning)
                antsolve.simulate(deck(wires))
