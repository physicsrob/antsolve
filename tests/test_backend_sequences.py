"""Reader, source order and network state from independent Fortran runs."""

import csv
import unittest

from antsolve import DeckError, parse_program
from antsolve.compat import simulate
from tests.fixtures import FIXTURES, lifetimes


class BackendSequences(unittest.TestCase):
    def test_free_reader_collapses_separators_and_ignores_comment_tail(self):
        head = "CE\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\n"
        # Only an explicit zero holds the real part of the drive at zero.
        for fields, voltage in (("0,2", 2j), (",2", 2)):
            with self.subTest(fields=fields):
                line = f"EX 0,, 1,4,0,{fields} ! ignore, 9"
                program = parse_program(head + line + "\nXQ\nEN\n")
                self.assertEqual(program.cards[3].raw, line)
                (event,) = program.executions
                self.assertEqual(event.model.sources, ((1, 4, voltage),))

    def test_fixed_reader_including_blanks_exponents_and_comments(self):
        # The 1981 reader treats embedded blanks as zero. A zero source defaults to 1 V.
        head = "CM MiXeD title\nCE\nGW1 2    7        0.        0.      -.25        0.        0.       .25      .001\nGE\n"
        for field, expected in (
            ("12.", 12),
            ("12", 0.012),
            ("1 2", 0.102),
            ("12 ", 0.12),
            ("1 2.", 102),
            ("12E-1", 0.0012),
            ("12.D-1", 1.2),
            ("12-1", 0.0012),
            ("12.-1", 1.2),
            ("12.,3.", 12 + 3j),
            ("", 0),
        ):
            with self.subTest(field=field):
                deck = head + f"EX  0    0    4    0{field:>10}\nXQ\nEN\n"
                program = parse_program(deck, dialect="fixed-bz")
                (event,) = program.executions
                self.assertEqual(program.cards[0].raw, "CM MiXeD title")
                self.assertEqual(event.feeds, ((102, 4),))
                self.assertEqual(event.model.sources[0][-1], expected or 1.0)
                (ex,) = [c for c in program.cards if c.code == "EX"]
                self.assertEqual(complex(*ex.reals[:2]), expected)
        deck = head + "EX  0    0    4    0          \nXQ\nEN\n"
        for old, bad in (
            ("CM", "cm"),
            ("CE", "cE"),
            ("EX", "ex"),
            ("GW", "gw"),
            (" " * 10 + "\nXQ", "     1.2.3\nXQ"),
            (" " * 10 + "\nXQ", "    12.!hi\nXQ"),
        ):
            with self.subTest(invalid=bad), self.assertRaises(DeckError):
                parse_program(deck.replace(old, bad), dialect="fixed-bz")

    def test_voltage_driven_network_lifetimes(self):
        expected = {}
        with (FIXTURES / "networks/expected.csv").open(encoding="ascii") as stream:
            for row in csv.DictReader(stream):
                expected.setdefault(row["case"], []).append(row)
        self.assertEqual(expected.keys(), lifetimes.CASES.keys() - {"stop"})
        with self.assertRaises(DeckError):
            parse_program(lifetimes.deck("stop"), dialect="fixed-bz")
        for name, events in expected.items():
            with self.subTest(case=name):
                run = simulate(lifetimes.deck(name), dialect="fixed-bz")
                solves = [r for r in run.results if r.execution.new_solution]
                for result, row in zip(solves, events, strict=True):
                    self.assertEqual(result.frequency_mhz, float(row["MHz"]))
                    self.assertEqual(
                        result.execution.trigger.line - len(lifetimes.GEOMETRY), int(row["trigger"])
                    )
                    (port,) = result.solution.ports
                    self.assertEqual(
                        (port.tag, port.segment), (int(row["tag"]), int(row["segment"]))
                    )
                    self.assertEqual(port.voltage, float(row["V"]))
                    z = complex(float(row["R_ohm"]), float(row["X_ohm"]))
                    self.assertAlmostEqual(port.impedance, z, delta=6e-4)
                    self.assertEqual(
                        [p.segment for p in result.solution.terminals],
                        list(map(int, row["terminals"].split())),
                    )

    def test_deferred_pattern_uses_ground_at_observation(self):
        # The first RP emits the pending NE. The first XQ after GN solves
        # without printing fields. The next XQ emits the original RP grid.
        deck = """CE
GW 1 7 0 0 .25 0 0 .75 .001
GW 2 7 .35 0 .25 .35 0 .75 .001
GE
EX 0 1 4 0 1
FR 0 2 0 0 220 40
NE 0 1 1 1 .15 .15 .5
FR 0 1 0 0 240
RP 0 3 1 0 30 0 45 0
GN 1
XQ
XQ
EN
"""
        for ground, angles in (("GN 1", [30, 75]), ("GN -1", [30, 75, 120])):
            with self.subTest(ground=ground):
                near, solve, pattern = simulate(deck.replace("GN 1", ground)).results
                self.assertEqual(near.observations[0].grid.kind, "NE")
                self.assertEqual(solve.observations, ())
                self.assertIs(solve.solution, pattern.solution)
                (obs,) = pattern.observations
                self.assertEqual(obs.grid.kind, "RP")
                self.assertEqual(obs.points[:, 0].tolist(), angles)
