"""Offline checks on fixed-column examples, saved topology and candidate decoding."""

from collections import Counter, defaultdict
from dataclasses import replace
import math
import unittest

from compatibility.joins import HERE, cases, ground
from compatibility.joins.replay import candidate
from compatibility.models import corpus
from compatibility.program import Unsupported, parse_program


class GroundBoundaryTests(unittest.TestCase):
    def test_intermediate_nodes_and_horizon_clipping(self):
        saved = {(r["program"], r["case"]): r for r in corpus.table(ground.ARCHIVE)}
        sizes = {"inside": 4, "edge": 3, "outside": 3, "two_planes": 6, "reverse": 1}
        stops = {"touch_up": "in_plane/1", "touch_down": "in_plane/4"}
        for program, dialect in (("nec", "fixed-bz"), ("nec2dx", "free")):
            jobs = list(ground.decks(program))
            self.assertEqual(corpus.sha(b"".join(data for _, data in jobs)), ground.PINS[program])
            for name, data in jobs:
                with self.subTest(program=program, name=name):
                    row = saved.pop((program, name))
                    self.assertEqual(row["input_sha256"], corpus.sha(data))
                    if name in stops:
                        self.assertEqual(row["native"], stops[name])
                        with self.assertRaisesRegex(Unsupported, "interior segment"):
                            parse_program(data, dialect)
                        continue
                    self.assertEqual(row["native"], "complete")
                    (execution,) = parse_program(data, dialect).executions
                    samples = [p for request in execution.requests for p in request.samples()]
                    self.assertEqual(len(samples), sizes.get(name, 0))
                    self.assertEqual(
                        " ".join(f"{a:.2f},{b:.2f}" for a, b in samples) or "-", row["angles"]
                    )
        self.assertFalse(saved)

    def test_fully_clipped_descending_cut_is_declined(self):
        deck = dict(ground.decks("nec2dx"))["reverse"]
        with self.assertRaisesRegex(Unsupported, "entire pattern below horizon"):
            parse_program(deck.replace(b"90.04", b"90.04001"), "free")


class TestJoins(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.examples = {case.name: case for case in cases()}
        cls.results = {r["case"]: r for r in corpus.table(HERE / "results.tsv")}
        cls.segments = defaultdict(list)
        for row in corpus.table(HERE / "segments.tsv"):
            cls.segments[row.pop("case")].append(row)

    def test_identity(self):
        self.assertEqual(set(self.examples), set(self.results))
        self.assertEqual(len(self.examples), 46)
        self.assertEqual(sum(map(len, self.segments.values())), 122)
        for name, c in self.examples.items():
            with self.subTest(name=name):
                data = c.deck()
                r = self.results[name]
                self.assertEqual(corpus.sha(data), r["input_sha256"])
                if name.startswith("edge-"):
                    self.assertEqual((HERE / (name + ".nec")).read_bytes(), data)
                rows = self.segments.get(name, [])
                self.assertEqual(len(rows), c.n if c.error == "-" else 0)
                if rows:
                    self.assertEqual(
                        " ".join(row["before"] + "," + row["after"] for row in rows), r["links"]
                    )
                observed = [{key: int(row[key]) for key in ("before", "after")} for row in rows]
                self.assertEqual(candidate(c, data, observed), r["candidate"])
        outcomes = Counter(r["outcome"] for r in self.results.values())
        self.assertEqual(
            outcomes,
            {
                "solved": 12,
                "geometry": 28,
                "in_plane/1": 3,
                "below/1": 1,
                "below/2": 1,
                "connection/0": 1,
            },
        )

    def test_ground_contact(self):
        for suffix, banner, image in (("minus", "1", "0"), ("zero", "0", "0"), ("plus", "1", "1")):
            name = "vertical-" + suffix
            r = self.results[name]
            self.assertEqual((r["ground_notice"], r["interpolation"]), (banner, image))
            self.assertEqual(self.segments[name][0]["before"], image)
        self.assertEqual(self.segments["vertical-minus"], self.segments["vertical-zero"])
        self.assertEqual(self.segments["descending"][-1]["after"], "5")
        self.assertEqual(self.results["pair-minus"]["links"], "0,2 1,0")
        self.assertEqual(self.results["pair-plus"]["links"], "0,1 2,0")
        self.assertEqual(self.results["level-negative"]["outcome"], "below/1")
        self.assertEqual(self.results["level-positive"]["outcome"], "in_plane/1")
        self.assertEqual(self.results["negative-snap"]["links"], "1,0")

    def test_threshold_precision(self):
        labels = ("edge-inside", "edge-nominal", "edge-outside")
        self.assertEqual(len({self.results[k]["wire_echo_sha256"] for k in labels}), 1)
        self.assertEqual(len({self.results[k]["input_sha256"] for k in labels}), 3)
        self.assertEqual([self.segments[k][0]["before"] for k in labels], ["1", "0", "0"])
        # WIRE stores the expanded endpoints. CONECT takes a fresh difference.
        _, p, q = self.examples["edge-nominal"].wires[0]
        start = p[2]
        step = (q[2] - start) / 5
        delta = (start + step) - start
        self.assertEqual(step * 0.001, start)
        self.assertLess(math.sqrt(delta * delta) * 0.001, start)
        self.assertEqual(
            [self.results[k]["X_ohm"] for k in labels], ["23.6986", "-2567.85", "-2567.85"]
        )

    def test_snap_keeps_interior_boundaries(self):
        snapped = self.segments["near-plus"]
        self.assertEqual(snapped, self.segments["snap-control"])
        self.assertEqual([s["length"] for s in snapped], ["1.0006", "1.0", "1.0", "1.0", "1.0"])
        self.assertEqual(
            [s["z"] for s in snapped[1:]], [s["z"] for s in self.segments["near-zero"][1:]]
        )
        self.assertNotEqual(
            self.results["near-plus"]["R_ohm"], self.results["snap-resplit"]["R_ohm"]
        )

    def test_wire_threshold_and_cycles(self):
        for label in ("inside", "equal", "axis"):
            self.assertEqual(self.results["gap-" + label]["links"], "0,2 1,0")
        for label in ("outside", "skew"):
            self.assertEqual(self.results["gap-" + label]["links"], "0,0 0,0")
        self.assertEqual(self.results["reverse"]["links"], "0,-2 0,-1")
        self.assertEqual(self.segments["gap-average"], self.segments["mean-control"])
        self.assertEqual(self.segments["tee-offset"], self.segments["tee-control"])
        self.assertEqual(self.results["tee"]["junction"], "1 -2 -3")
        self.assertEqual(self.results["tee"]["links"], self.results["tap"]["links"])
        self.assertEqual(self.results["cross-middle"]["links"], "0,0 0,0")
        self.assertEqual(self.results["cross-node"]["junction"], "1 -2 3 -4")

    def test_asymmetric(self):
        first = self.examples["short-first"].deck().splitlines()
        first[1], first[2] = first[2], first[1]
        self.assertEqual(first, self.examples["long-first"].deck().splitlines())
        self.assertEqual(self.results["short-first"]["links"], "0,0 1,0")
        self.assertEqual(self.results["long-first"]["outcome"], "connection/0")
        for name in ("short-first", "long-first", "cross-node"):
            with self.assertRaises(ValueError):
                replace(self.examples[name], drive=1).deck()

    def test_ground_symmetry(self):
        for suffix, cell, flag in (
            ("minus", "2", "0"),
            ("zero", "1", "2"),
            ("x", "1", "1"),
            ("xz-minus", "2", "2"),
            ("xz-zero", "1", "2"),
        ):
            r = self.results["mirror-" + suffix]
            self.assertEqual((r["cell"], r["symmetry"]), (cell, flag))
        self.assertEqual(self.results["mirror-plus"]["outcome"], "below/2")
        self.assertEqual(
            [r["tag"] for r in self.segments["mirror-xz-minus"]], ["1", "11", "21", "31"]
        )
