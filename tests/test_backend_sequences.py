"""Check the production reader and execution order against saved Fortran evidence."""

import csv
import json
import unittest

from compatibility import lifetimes
from compatibility.grammar import printed
from compatibility.sequences.reference import evidence
from compatibility.sequences.trace import trace
from necneo import DeckError, Unsupported, parse_program, simulate


class BackendSequences(unittest.TestCase):
    def test_fixed_reader_including_comment_case(self):
        with printed.EVIDENCE.open(encoding="ascii", newline="") as stream:
            expected = {
                r["name"]: r
                for r in csv.DictReader(stream, delimiter="\t")
                if r["profile"] == "nec"
            }
        for name, data in printed.decks():
            with self.subTest(name=name):
                row = expected[name]
                if row["en"] == "0":
                    with self.assertRaises(DeckError):
                        parse_program(data, dialect="fixed-bz")
                    continue
                program = parse_program(data, dialect="fixed-bz")
                (event,) = program.executions
                self.assertEqual(program.cards[0].raw.encode("ascii"), data.splitlines()[0])
                self.assertEqual(event.feeds, ((int(row["tag"]), 4),))
                self.assertEqual(
                    event.model.sources[0][-1], complex(float(row["v_real"]), float(row["v_imag"]))
                )
                (ex,) = [c for c in program.cards if c.code == "EX"]
                self.assertEqual(ex.reals[:2], (float(row["f1"]), float(row["f2"])))

    def test_control_order_and_restarts(self):
        for probe, expected in evidence():
            with self.subTest(name=probe.name):
                if probe.name in ("near_with_kernel", "near_over_ground"):
                    with self.assertRaisesRegex(Unsupported, "near fields"):
                        parse_program(probe.deck)
                    continue
                observed = trace(probe, simulate(probe.deck).listing)
                for key in ("events", "wavelengths_m", "layout_sha256"):
                    self.assertEqual(observed[key], expected[key])

    def test_voltage_driven_network_lifetimes(self):
        # EX I4=10 requests a diagnostic outside the backend's current subset.
        # Clear just this field, keeping the original excitations and control order.
        for row in map(json.loads, lifetimes.EVIDENCE.read_text("ascii").splitlines()):
            if row["program"] != "nec" or "W" in row["controls"]:
                continue
            name = row["case"]
            with self.subTest(name=name):
                lines = lifetimes.deck(name).splitlines(keepends=True)
                data = b"".join(
                    line[:15] + b"    0" + line[20:] if line.startswith(b"EX") else line
                    for line in lines
                )
                if name == "stop":
                    with self.assertRaises(DeckError):
                        parse_program(data, dialect="fixed-bz")
                    continue
                run = simulate(data, dialect="fixed-bz")
                expected = [e for e in row["events"] if e["event"] == "solve"]
                solves = [r for r in run.results if r.execution.new_solution]
                self.assertEqual(len(solves), len(expected))
                for result, event in zip(solves, expected, strict=True):
                    self.assertEqual(result.frequency_mhz, event["mhz"])
                    self.assertEqual(
                        result.execution.trigger.line - len(lifetimes.GEOMETRY), event["card"]
                    )
                    (port,) = result.solution.ports
                    feed = event["feed"]
                    self.assertEqual([port.tag, port.segment], feed[:2])
                    self.assertEqual(port.voltage, complex(*feed[2:4]))
                    self.assertAlmostEqual(port.impedance, complex(*feed[6:8]), delta=6e-4)
                    self.assertEqual(
                        [p.segment for p in result.solution.terminals],
                        [int(t[1]) for t in event["terminals"]],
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
