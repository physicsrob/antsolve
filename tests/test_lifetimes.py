"""Network controls on the reconstructed listing and the restored NEC2DX reader."""

from collections import Counter
import json
import unittest

from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.lifetimes import CASES, EVIDENCE, HERE, deck
from compatibility.lifetimes.balance import identify, residual
from compatibility.lifetimes.trace import ORDINAL_STOP, trace
from compatibility.lineage.cards import fixed_records


class NetworkLifetime(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {
            (r["case"], r["program"]): r
            for r in map(json.loads, EVIDENCE.read_text("ascii").splitlines())
        }

    def events(self, case, kind="solve", program="nec"):
        return [r for r in self.rows[case, program]["events"] if r["event"] == kind]

    def same_solution(self, a, b):
        for key in ("mhz", "wave", "feed", "terminals", "currents_sha256"):
            self.assertEqual(a[key], b[key], key)

    def test_fixed_controls_and_bounds(self):
        self.assertEqual((HERE / "wave.nec").read_bytes(), deck("wave"))
        self.assertEqual((len(self.rows), len(EVIDENCE.read_text().splitlines())), (40, 40))
        for name, controls in CASES.items():
            data = deck(name)
            self.assertEqual(driver.prepare(data, driver.I3), (data, None))
            cards = list(fixed_records(data))
            self.assertEqual((len(cards), cards[-1][0]), (len(controls.split()) + 4, "EN"))
            self.assertLessEqual(len(controls.split()), 10)
            for program in ("nec", "nec2dx-bz"):
                row = self.rows[name, program]
                self.assertEqual(row["input_sha256"], sha(data))
                self.assertEqual(row["controls"], controls)
                self.assertEqual(row["status"], 0)
                self.assertEqual(row["outcome"], "ordinal_stop" if name == "stop" else "complete")
                self.assertRegex(row["listing_sha256"], r"^[0-9a-f]{64}$")
                manifest = HERE.parent / (
                    "printed/build.json" if program == "nec" else "lineage/evidence/build.json"
                )
                build = json.loads(manifest.read_text())
                binary = (
                    build["executables"]["nec"]["sha256"]
                    if program == "nec"
                    else build["readers"][program]["binary_sha256"]
                )
                self.assertEqual(row["binary_sha256"], binary)

    def test_both_builds_match_except_four_sweep_diagnostics(self):
        counts, differences = Counter(), []
        for case in CASES:
            a, b = (self.rows[case, p]["events"] for p in ("nec", "nec2dx-bz"))
            for left, right in zip(a, b, strict=True):
                counts[left["event"]] += 1
                self.assertEqual(left.keys(), right.keys())
                differences.extend((case, k) for k, v in left.items() if v != right[k])
        self.assertEqual(counts, dict(frequency=24, matrix=24, solve=37, pattern=7, ordinal_stop=1))
        self.assertEqual(differences, [("sweep", "asymmetry")] * 4)

    def test_declared_network_and_active_network(self):
        first, second, third = self.events("wave")
        self.assertEqual(first["definitions"], ["NT"])
        self.assertEqual(second["definitions"], third["definitions"])
        self.assertEqual(third["definitions"], ["NT", "TL"])
        self.assertIsNone(second["asymmetry"])
        self.assertIsNotNone(third["asymmetry"])
        self.same_solution(second, self.events("wave_nt")[0])
        self.same_solution(third, self.events("wave_both")[0])
        self.same_solution(self.events("replace")[1], self.events("wave_tl")[0])
        self.assertEqual(second["segment4"][2:], [0.0015771, 127.425])
        self.assertEqual(third["segment4"][2:], [0.0011215, 167.600])

    def test_identify_from_both_nodes_without_using_network_labels(self):
        for program in ("nec", "nec2dx-bz"):
            failures = []
            fits = Counter()
            for name in CASES:
                for solve in self.events(name, program=program):
                    if solve["terminals"]:
                        fit = identify(solve)
                        fits[fit] += 1
                        shown = "+".join(sorted(solve["definitions"]))
                        if shown != fit:
                            failures.append((name, solve["card"], shown, fit))
                            self.assertGreater(residual(solve, shown)[1], 260000)
            self.assertEqual(fits, {"NT": 10, "NT+TL": 20, "TL": 2, "NT+TX": 1})
            self.assertEqual(
                failures, [(case, 6, "NT+TL", "NT") for case in ("wave", "change_kind")]
            )

    def test_current_balance_rejects_incomplete_or_inconsistent_ports(self):
        source = self.events("wave")[1]
        with self.assertRaisesRegex(ValueError, "two network ports"):
            identify(dict(source, terminals=source["terminals"][:1]))
        damaged = [t.copy() for t in source["terminals"]]
        damaged[1][5] *= -1
        with self.assertRaisesRegex(ValueError, "consistent group"):
            identify(dict(source, terminals=damaged))

    def test_refresh_without_a_structure_rebuild(self):
        for case in ("reload", "change_kind"):
            self.assertEqual(len(self.events(case, "matrix")), 1)
            self.same_solution(self.events(case)[-1], self.events("wave_both")[0])
        self.same_solution(self.events("change_kind")[2], self.events("mixed")[0])
        self.assertEqual([m["card"] for m in self.events("wave", "matrix")], [3, 8])

    def test_pending_line_and_voltage_changes(self):
        first, second, other = self.events("drive")
        self.assertEqual(len(self.events("drive", "matrix")), 1)
        self.assertEqual([s["feed"][1] for s in (first, second, other)], [4, 4, 11])
        self.assertEqual([s["terminals"][-1][1] for s in (first, second, other)], [4, 4, 11])
        self.assertEqual(first["feed"][6:8], second["feed"][6:8])
        self.assertEqual(other["feed"][6:8], [20.2517, -5.61022])
        self.assertEqual(first["power"], [0.02824, 0.0077019, 0, 0.020538, 27.27])
        self.assertEqual(second["power"][0], 4 * first["power"][0])
        cut, single = self.events("pending", "pattern")
        self.assertEqual(cut["theta65"], single["theta65"])
        self.assertEqual([s["card"] for s in self.events("pending")], [3, 7])
        self.assertEqual(
            [single["theta65"][4], self.events("mixed", "pattern")[0]["theta65"][4]],
            [-10.22, -2.44],
        )
        self.same_solution(self.events("pending")[1], second)

    def test_line_interpretation_and_grouping(self):
        mixed = self.events("mixed")[0]
        for case in ("explicit", "flags", "reverse"):
            self.same_solution(self.events(case)[0], mixed)
        self.assertEqual(self.events("reverse")[0]["definitions"], ["TL", "NT"])
        self.assertEqual(self.events("crossed")[0]["feed"][6:8], [25.5890, 3.37519])

    def test_group_clear_and_in_group_stop(self):
        for case in ("cancel_nt", "cancel_tl", "clear"):
            self.same_solution(self.events(case)[1], self.events("unconnected")[0])
            self.assertEqual(len(self.events(case, "matrix")), 1)
        self.assertEqual(self.events("stop", "ordinal_stop")[0]["card"], 4)
        with self.assertRaisesRegex(ValueError, "empty"):
            trace("stop", "")
        for name in ("clear", "stop"):
            with self.assertRaises(ValueError):
                trace(name, ORDINAL_STOP)

    def test_repeated_sweep(self):
        solutions = self.events("sweep")
        self.assertEqual([s["mhz"] for s in solutions], [200, 250, 250, 200, 250])
        self.assertEqual([s["card"] for s in self.events("sweep", "matrix")], [5, 5, 9, 9])
        self.same_solution(solutions[0], solutions[3])
        self.same_solution(solutions[1], solutions[2])
        self.same_solution(solutions[1], solutions[4])
        self.assertEqual(
            [s["asymmetry"][0] for s in solutions], [0, 8.453e-16, 8.453e-16, 2.835e-15, 8.485e-16]
        )
