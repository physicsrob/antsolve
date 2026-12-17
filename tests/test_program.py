"""Control semantics are checked independently from the electromagnetic solver."""

from collections import Counter
import csv
from pathlib import Path
import unittest

from compatibility.cases import cases, widen_geometry
from compatibility.grammar import PROFILES, trials
from compatibility.program import DeckError, Unsupported, parse_program
from experiments.reference.deck import fixed

BASE = b"CE\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\nEX 0 1 4 0 1\n"


class ProgramTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.decks = {
            code: {c.name: c.data for c in cases(code)} for code in ("free", "fixed", "fixed81")
        }

    def events(self, name, dialect="free"):
        return parse_program(self.decks[dialect][name], dialect).executions

    def test_original_bytes_and_locations(self):
        for dialect in self.decks:
            raw = self.decks[dialect]["example1"].replace(b"\n", b"\r\n")
            p = parse_program(raw, dialect)
            self.assertEqual(p.source, raw)
            self.assertEqual([e.trigger.line for e in p.executions], [5, 8])
            self.assertEqual(p.cards[1].raw.encode(), raw.splitlines()[1])
            self.assertEqual(p.cards[-1].code, "EN")

    def test_frequencies_and_triggers(self):
        for dialect in self.decks:
            for name, solves, patterns in [
                ("fr_rp", [200, 250, 300], [200, 250, 300]),
                ("fr_xq_rp", [200, 250, 300], [300]),
                ("fr_xq_fr_rp", [200, 250, 300] * 2, [200, 250, 300]),
                ("multiplicative", [200, 240, 288], [200, 240, 288]),
                ("fr_override", [255], []),
                ("xq_xq", [299.8], []),
            ]:
                with self.subTest(name=name, dialect=dialect):
                    events = self.events(name, dialect)
                    self.assertEqual([e.model.f for e in events if e.new_solution], solves)
                    self.assertEqual(
                        [e.model.f for e in events if any(g.kind == "RP" for g in e.requests)],
                        patterns,
                    )
                    self.assertEqual([e.ordinal for e in events], list(range(1, len(events) + 1)))

    def test_near_deferred_and_overwritten(self):
        p = parse_program(self.decks["free"]["fr_ne_nh_rp"], "free")
        self.assertEqual(len(p.near_replacements), 1)
        self.assertEqual(p.cards[p.near_replacements[0] - 1].code, "NH")
        self.assertEqual([[g.kind for g in e.requests] for e in p.executions], [["NH", "RP"]] * 3)
        self.assertEqual([e.step for e in p.executions], [1, 2, 3])
        self.assertEqual(len(list(p.executions[1].requests[0].samples())), 4)
        events = self.events("fr_ne_xq_rp")
        self.assertEqual([e.requests[0].kind for e in events], ["NE", "NE", "NE", "RP"])
        self.assertFalse(events[-1].new_solution)
        self.assertFalse(events[-1].frequency_header)

    def test_current_and_charge_selections(self):
        (p,) = self.events("print_selection")
        self.assertEqual(p.currents, (7, 8, 9, 10))
        self.assertEqual(p.charges, (9,))
        (p,) = self.events("suppress")
        self.assertFalse(p.currents)
        self.assertFalse(p.charges)

    def test_pattern_order_and_default_cuts(self):
        first, second = self.events("rp_xq_rp")
        self.assertFalse(second.new_solution)
        self.assertEqual(
            list(second.requests[0].samples()),
            [(45, 15), (75, 15), (105, 15), (45, 75), (75, 75), (105, 75)],
        )
        (plane,) = self.events("plane_cuts")
        samples = list(plane.requests[0].samples())
        self.assertEqual(
            [samples[i] for i in [0, 90, 91, -1]], [(0, 0), (90, 0), (0, 90), (90, 90)]
        )

    def test_absolute_and_tag_relative_numbers(self):
        one, two = self.events("repeated_tag")
        self.assertEqual(one.feeds, two.feeds)
        self.assertEqual(one.feeds, ((9, 13),))
        self.assertNotEqual(one.model.sources, two.model.sources)
        self.assertEqual(self.events("phased")[0].feeds, ((1, 11), (2, 32)))

    def test_load_and_excitation_blocks(self):
        events = self.events("loads")
        self.assertEqual([len(e.model.loads) for e in events], [0, 2, 1, 0])
        self.assertEqual([e.frequency_header for e in events], [True, False, False, False])
        self.assertEqual([e.model.loads[0][2] for e in events[1:3]], [11, 4])
        self.assertEqual(
            [e.feeds for e in self.events("new_excitation")], [((1, 11),), ((1, 5),), ((1, 5),)]
        )
        self.assertEqual([e.kh for e in self.events("kh")], [1, 999])

    def test_new_job_discards_previous_state(self):
        a, b, c, d = self.events("next_job")
        self.assertEqual((a.job, b.job, c.job, d.job), (1, 1, 1, 2))
        self.assertEqual((d.ordinal, d.step, d.model.f), (1, 1, 299.8))
        self.assertTrue(d.new_solution and d.frequency_header)

    def test_free_comments_and_numbers(self):
        raw = BASE.replace(b"GW 1 7", b"GW 1.,7").replace(b".001\n", b"1.D-3 ! wire\n")
        (e,) = parse_program(raw + b"FR 0 1 0 0 2.5E2\nXQ\nEN\n", "free").executions
        self.assertEqual(e.model.f, 250)
        self.assertEqual(e.model.wires[0].radius, 0.001)

    def test_native_token_matrix(self):
        saved = Path(__file__).resolve().parents[1] / "compatibility/grammar/results.tsv"
        with saved.open() as f:
            expected = {(r["profile"], r["name"]): r for r in csv.DictReader(f, delimiter="\t")}
        results = Counter()
        for profile in PROFILES:
            dialect = {"nec2dx-i3": "fixed", "nec2dx-bz": "fixed-bz", "nec81": "fixed81"}.get(
                profile, "free"
            )
            for name, data in trials(profile):
                with self.subTest(profile=profile, case=name):
                    row = expected.pop((profile, name))
                    if row["trailer"] == "0" or name == "tab_split":
                        with self.assertRaises(DeckError):
                            parse_program(data, dialect)
                        results["tab" if name == "tab_split" else "rejected"] += 1
                        continue
                    program = parse_program(data, dialect)
                    (event,) = program.executions
                    self.assertEqual(event.feeds, ((int(row["tag"]), 4),))
                    self.assertEqual(
                        event.model.sources[0][-1],
                        complex(float(row["v_real"]), float(row["v_imag"])),
                    )
                    self.assertEqual(
                        program.cards[3].reals[:2], (float(row["f1"]), float(row["f2"]))
                    )
                    results["matched"] += 1
        self.assertFalse(expected)
        self.assertEqual(results, {"matched": 134, "rejected": 24, "tab": 2})

    def test_fixed_and_sun4_alignments(self):
        fixed_data = self.decks["fixed"]["example1"]
        wider = widen_geometry(fixed_data)
        self.assertEqual(wider, self.decks["fixed81"]["example1"])
        self.assertEqual(self.events("example1", "fixed"), self.events("example1", "fixed81"))
        self.assertEqual(
            self.events("example1", "fixed")[1].model, self.events("example1", "free")[1].model
        )
        with self.assertRaises(DeckError):
            parse_program(wider, "fixed")
        tag = wider.replace(b"GW   0", b"GW1234")
        self.assertEqual(parse_program(tag, "fixed81").executions[0].feeds, ((1234, 4),))

    def test_fixed_implied_decimals(self):
        lines = [
            "CE",
            "GW  1    7" + "".join(f"{s:>10}" for s in ("", "", "-25000", "", "", "25000", "100")),
            "GE",
            "FR  0    1    0    0" + "    250000",
            fixed(("EX", 0, 1, 4, 0, 1.0)),
            "XQ",
            "EN",
        ]
        (e,) = parse_program("\n".join(lines), "fixed").executions
        self.assertEqual(e.model.f, 250)
        self.assertEqual(e.model.wires[0].a[2], -0.25)
        self.assertEqual(e.model.wires[0].radius, 0.001)

    def test_gs_scales_preceding_geometry_including_radius(self):
        data = BASE.replace(b"GE\n", b"GS 0 0 2.\nGW 2 3 .2 0 .1 .2 0 .4 .005\nGE\n")
        (e,) = parse_program(data + b"XQ\nEN\n", "free").executions
        first, last = e.model.wires
        self.assertEqual((first.a[2], first.b[2], first.radius), (-0.5, 0.5, 0.002))
        self.assertEqual((last.a[2], last.radius), (0.1, 0.005))

    def test_invalid_and_unsupported_inputs_rejected(self):
        for suffix in (
            b"XQ\n",
            b"XQ\nEN\nCE",
            b"NX\n",
            b"FR 1 4 0 0 299.8 0\nXQ\nEN",
            b"EX 0 1 4 0 2\nXQ\nEN",
            b"FR 0 1 0 0 1E50000\nXQ\nEN",
            b"RP 0 -1 0 0\nEN",
            b"FR 0 2 0 0 200 50\nNE 0 1 1 1\nEN",
            b"LD 0 1 7 10\nXQ\nEN",
            b"XQ\nEN\nXQ",
            b"XQ\rEN",
            b"XQ\nEN \t",
            b"FR 0 1 0 0 nan\nEN",
            b"XQ\n\xff",
        ):
            with self.subTest(suffix=suffix), self.assertRaises(DeckError) as raised:
                parse_program(BASE + suffix, "free")
            self.assertTrue(raised.exception.line > 0)
        for suffix in (
            b"GN 2 0 0 0 13 .005",
            b"LD 4",
            b"EX 5",
            b"SP 0",
            b"FR 3,,1",
            b"FR 0" + b" " * 80 + b"1",
            b"NT 1",
            b"RP 1",
            b"RP 0 91 1 1200",
            b"NE 1 1 1 1",
        ):
            with self.subTest(suffix=suffix), self.assertRaises(Unsupported):
                parse_program(BASE + suffix + b"\nXQ\nEN", "free")
        with self.assertRaises(ValueError):
            parse_program(BASE, "auto")

    def test_ground_contact_and_horizon(self):
        with self.assertRaisesRegex(DeckError, "below ground"):
            parse_program(BASE + b"GN 1\nXQ\nEN", "free")
        data = BASE.replace(b"-.25", b"0").replace(b"GE\n", b"GE 1\n")
        (e,) = parse_program(data + b"GN 1\nRP 0 181 2 1001 0 0 1 180\nEN", "free").executions
        self.assertEqual(len(list(e.requests[0].samples())), 182)
        self.assertTrue(e.requests[0].average and e.requests[0].vertical_horizontal)
        with self.assertRaises(Unsupported):
            parse_program(data + b"GN 0 0 0 0 13 .005\nXQ\nEN", "free")


if __name__ == "__main__":
    unittest.main()
