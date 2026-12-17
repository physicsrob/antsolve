"""Replay structural NEC2DX evidence without a compiler, binary or network."""

from collections import Counter
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from compatibility.backend import execute
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.program import parse_program
from compatibility.sequences.check import compare
from compatibility.sequences.reference import EVIDENCE, evidence
from compatibility.sequences.trace import trace
from compatibility.writer import render
from experiments.tensor.wire import Plan


class SequenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = {p.name: (p, row) for p, row in evidence()}

    def events(self, name, *kinds):
        return [event for event in self.cases[name][1]["events"] if event[1] in kinds]

    def test_reference_provenance_and_bounds(self):
        header = json.loads(EVIDENCE.read_text().splitlines()[0])
        manifest = Path(driver.__file__).with_name("build.json").read_bytes()
        self.assertEqual(header["build_sha256"], sha(manifest))
        self.assertEqual(
            header["binary_sha256"], json.loads(manifest)["executables"]["nec2dx"]["sha256"]
        )
        self.assertEqual(len(self.cases), 81)
        self.assertEqual(len({row["input_sha256"] for _, row in self.cases.values()}), 81)
        for p, row in self.cases.values():
            with self.subTest(name=p.name):
                self.assertEqual(driver.prepare(p.deck, driver.DX), (p.deck, None))
                self.assertLessEqual(len(p.controls), 15)
                self.assertRegex(row["listing_sha256"], r"^[a-f0-9]{64}$")
                headers = self.events(p.name, "frequency")
                self.assertEqual(
                    row["wavelengths_m"], [float(f"{299.8 / f:.4E}") for _, _, f in headers]
                )

    def test_frequency_matrix_feed_and_fields_are_independent(self):
        counts = Counter(ev[1] for _, row in self.cases.values() for ev in row["events"])
        keys = (
            "frequency",
            "matrix",
            "feed",
            "current",
            "charge",
            "power",
            "NE",
            "NH",
            "RP",
            "replace",
        )
        self.assertEqual([counts[k] for k in keys], [146, 169, 177, 176, 12, 177, 36, 27, 101, 4])
        for action, headers, builds, solves in (
            ("PT", 1, 1, 1),
            ("EX6", 1, 1, 2),
            ("KH", 1, 2, 2),
            ("FR1", 2, 2, 2),
        ):
            kinds = ("frequency", "matrix", "feed")
            self.assertEqual(
                tuple(len(self.events("restart_" + action, k)) for k in kinds),
                (headers, builds, solves),
            )

    def test_cut_leaves_source_and_load_blocks_open(self):
        for cut in ("XQ1", "XQ2", "XQ3"):
            self.assertEqual(
                self.events("source_" + cut, "feed"),
                [[2, "feed", [11, 1]], [6, "feed", [11, 1], [6, 0.5]]],
            )
            self.assertEqual(
                self.events("load_" + cut, "LD"),
                [[3, "LD", 5, 5], [7, "LD", 5, 5], [7, "LD", 15, 10]],
            )
        self.assertEqual(
            self.events("source_XQ", "feed"),
            [[2, "feed", [11, 1]], [4, "feed", [6, 0.5]], [6, "feed", [6, 0.5]]],
        )

    def test_delayed_load_uses_the_previous_matrix_until_rebuild(self):
        p, _ = self.cases["pending_loads"]
        program = parse_program(p.deck, "free")
        with patch.object(Plan, "assemble", autospec=True, side_effect=Plan.assemble) as assemble:
            results = list(execute(program, "numpy"))
        self.assertEqual(assemble.call_count, 2)
        self.assertEqual(
            [[ld[2] for ld in r.execution.model.loads] for r in results], [[5], [5], [5, 15]]
        )
        self.assertEqual([r.execution.matrix_setup for r in results], [True, False, True])

    def test_near_replacement_depends_on_the_intervening_card(self):
        for tag in ("PT", "PQ", "EX6", "LD5", "FR2", "KH", "GNoff"):
            warnings = self.events("replace_" + tag, "replace")
            self.assertEqual(warnings, [[5, "replace"]] if tag in ("PT", "PQ") else [])
        self.assertEqual(self.events("two_warnings", "replace"), [[4, "replace"], [6, "replace"]])

    def test_pending_fields_survive_until_a_matching_execution(self):
        self.assertEqual(self.events("pending_at_end", "NE"), [])
        self.assertEqual(
            self.events("defer_EX6", "NE", "RP"), [[6, "NE", "NE", 2], [7, "RP", "RP2", 2]]
        )
        self.assertEqual(
            self.events("second_execute", "NE", "RP"), [[6, "NE", "NE", 2], [7, "RP", "RP", 6]]
        )
        for name, grid, n in (("carry_pattern", "RP", 6), ("carry_cut", "XQ2", 91)):
            self.assertEqual(
                self.events(name, "NE", "NH", "RP"),
                [[5, "NE", "NE", 2]] + [[8, "NH", "NH", 2], [8, "RP", grid, n]] * 2,
            )

    def test_print_switch_and_ground_horizon(self):
        self.assertEqual(
            self.events("print_switch", "current", "charge"),
            [
                [4, "current", 4, 6],
                [4, "charge", 7, 8],
                [10, "charge", 1, 21],
                [14, "current", 1, 21],
            ],
        )
        self.assertEqual([ev[-1] for ev in self.events("ground_switch", "RP")], [6, 4, 4, 6])
        self.assertEqual(self.events("kernel_headers", "EK"), [[8, "EK"]])

    def test_only_the_two_declared_near_modes_are_unsupported(self):
        unsupported = set()
        for p, row in self.cases.values():
            with self.subTest(name=p.name):
                result = compare(p, row)
                if result["status"] == "unsupported":
                    unsupported.add(p.name)
                else:
                    self.assertEqual(result["status"], "matched")
        self.assertEqual(unsupported, {"near_with_kernel", "near_over_ground"})

    def test_dropped_matrix_and_changed_echo_are_detected(self):
        p, row = self.cases["pending_loads"]
        listing = render(p.deck, "free", backend="numpy")
        self.assertNotEqual(trace(p, listing.replace("FILL=", "MISS=", 1))["events"], row["events"])
        spaced = listing.replace("- - - CURRENTS", " - - - CURRENTS", 1)
        self.assertNotEqual(trace(p, spaced)["layout_sha256"], row["layout_sha256"])
        with self.assertRaisesRegex(ValueError, "control echo"):
            trace(p, listing.replace("   EX   0", "   EX   1", 1))


if __name__ == "__main__":
    unittest.main()
