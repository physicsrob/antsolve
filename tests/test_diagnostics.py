"""Offline tests of guide coverage, source mapping and bounded control outcomes."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import tempfile
import unittest

from compatibility.diagnostics import HERE, audit, replay


class DiagnosticAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.events = list(audit.observations())
        cls.index = audit.combine(cls.events)
        cls.controls = {
            (r["program"], r["case"]): r for r in audit.rows("diagnostics/controls.tsv")
        }

    def test_guide_and_margin_coverage(self):
        self.assertEqual((HERE / "index.tsv").read_bytes(), audit.render(self.index))
        self.assertEqual([int(r["id"]) for r in self.index], list(range(1, 47)))
        self.assertEqual(
            Counter(r["effect"] for r in self.index), {"stop": 37, "continue": 8, "conditional": 1}
        )
        addresses = [s for r in self.index for s in r["print_sites"].split()]
        self.assertEqual(len(addresses), 57)
        self.assertEqual(len(set(addresses)), 57)
        self.assertTrue(all(r["print_sites"] for r in self.index))
        pending = [r for r in self.index if r["guide"] == "verify"]
        self.assertEqual(len(pending), 13)
        self.assertEqual([r["id"] for r in pending if r["effect"] == "continue"], ["9"])
        self.assertEqual(self.index[3]["print_sites"], "BL21@43")

    def test_untrusted_sources(self):
        guide = list(audit.rows("contracts/diagnostics.tsv"))
        notes = list(audit.rows("diagnostics/review.tsv"))
        for change in (
            {"id": "0"},
            {"print_rows": "4976 4976"},
            {"print_rows": "236"},
            {"effect": "continue"},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                list(audit.sites(guide, [{**notes[0], **change}, *notes[1:]]))
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "transcription" / "nec.f"
            f.parent.mkdir()
            f.write_bytes(b"      STOP\n")
            with self.assertRaisesRegex(ValueError, "unreviewed"):
                audit.source(Path(folder))

    def test_sightings(self):
        def scope(key):
            return [int(r["id"]) for r in self.index if r["observed"] == key]

        self.assertEqual(scope("historical"), [1, 2, 18, 21, 22, 26, 27, 28, 29, 30, 31, 37])
        self.assertEqual(
            scope("unseen"), [4, 6, 9, 12, 13, 14, 17, 33, 35, 38, 39, 41, 42, 43, 44, 45]
        )
        self.assertEqual(len(scope("ports")), 18)
        self.assertEqual(
            Counter(r["action"] for r in self.events),
            {"io": 10, "guard": 10, "stop": 111, "continue": 12},
        )
        self.assertEqual(
            {e["id"] for e in self.events if e["action"] == "io"}, {"eof", "grid-open", "file-open"}
        )
        self.assertEqual(
            [(r["id"], r["guards"]) for r in self.index if r["guards"]], [("33", 6), ("42", 4)]
        )
        self.assertEqual(self.index[45]["nec2dx"], 4)
        self.assertEqual(len([e for e in self.events if e["id"] == "46"]), 3)
        self.assertIn("lifetimes/stop", self.index[0]["cases"])
        self.assertEqual(self.index[1]["cases"], "joins/long-first")
        for e in self.events:
            data = (audit.ROOT / e["path"]).read_text().splitlines()[e["line"] - 1]
            self.assertIn(e["case"], data)

    def test_observation_integrity(self):
        e = next(r for r in self.events if r["action"] == "stop")
        for change in (
            {"action": "continue"},
            {"channel": "stderr"},
            {"program": "unknown"},
            {"id": "47"},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                audit.combine([{**e, **change}])

    def test_deck_identity_and_bounds(self):
        inputs = dict(replay.decks())
        self.assertEqual(len(inputs), 11)
        self.assertEqual(len(self.controls), 22)
        for name, data in inputs.items():
            codes = [line[:2] for line in data.decode("ascii").splitlines()]
            self.assertEqual(codes[:4], ["CE", "GW", "GW", "GE"])
            self.assertEqual(codes[-1], "EN")
            if name == "full" or name.endswith("31"):
                self.assertLessEqual(set(codes[4:-1]), {"LD", "EX", "TL", "NT"})
                self.assertEqual(len(codes[4:-1]), 120 if name == "full" else 31)
            for program in ("nec", "nec2dx-bz"):
                r = self.controls[program, name]
                self.assertEqual(r["status"], "0")
                self.assertEqual(r["input_sha256"], sha256(data).hexdigest())
                if r["outcome"] == "stop":
                    self.assertEqual(r["current_sha256"], "-")

    def test_declaration_limits(self):
        for p in ("nec", "nec2dx-bz"):
            self.assertEqual(self.controls[p, "full"]["echoes"], "121")
            for k, number in (("ex31", "29"), ("disc31", "29"), ("mixed31", "31")):
                self.assertEqual(self.controls[p, k]["diagnostic"], number)
                self.assertEqual(self.controls[p, k]["echoes"], "31")
        self.assertEqual(self.controls["nec", "load31"]["diagnostic"], "30")
        self.assertEqual(self.controls["nec2dx-bz", "load31"]["outcome"], "parsed")

    def test_tagged_lookup_and_warning_order(self):
        for p in ("nec", "nec2dx-bz"):
            cases = {k: r for (program, k), r in self.controls.items() if program == p}
            self.assertEqual(cases["ex8"]["diagnostic"], "27")
            self.assertEqual(cases["absent"]["diagnostic"], "26")
            self.assertEqual(cases["load8"]["listed_loads"], "1")
            self.assertEqual(cases["load8"]["diagnostic"], "-")
            self.assertEqual(cases["zero_first"]["diagnostic"], "-")
            self.assertEqual(cases["zero_last"]["diagnostic"], "28")
            for key in ("R_ohm", "X_ohm", "current_sha256"):
                self.assertNotEqual(cases["bare"][key], "-")
                self.assertEqual(cases["bare"][key], cases["load8"][key])
                self.assertEqual(cases["zero_first"][key], cases["zero_last"][key])
            self.assertNotEqual(
                cases["zero_first"]["current_sha256"], cases["bare"]["current_sha256"]
            )
            self.assertAlmostEqual(
                float(cases["zero_first"]["R_ohm"]) - float(cases["bare"]["R_ohm"]), 10
            )


if __name__ == "__main__":
    unittest.main()
