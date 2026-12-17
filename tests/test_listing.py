import csv
import unittest

import numpy as np

from experiments.reference.deck import fields as card_fields
from experiments.reference.deck import fixed_real, parse
from experiments.reference.guide import evaluate, events, fixture, published
from experiments.reference.listing import polarizations, render, solve_deck
from experiments.reference.models import MODELS, RESULTS
from experiments.reference.pipeline import measure, scan
from experiments.tensor.near import fields
from experiments.tensor.wire import Plan


class Listing(unittest.TestCase):
    def test_guide_job(self):
        for style in ("fixed", "free"):
            text = fixture(style)
            trace = events(text, style)
            self.assertEqual([e[0] for e in trace], ["XQ", "NE"])
            self.assertFalse(trace[0][2])
            self.assertTrue(trace[1][2])
            self.assertEqual(trace[0][1].sources, trace[1][1].sources)
            for (_, model, _, req), expected in zip(trace, published(), strict=True):
                values = evaluate(model, model.f * 1e6, req)
                for k, v in expected.items():
                    self.assertLess(abs(values[k] / v - 1), 2e-4)
            with self.assertRaises(ValueError):
                events(text + "GW\n", style)

    def test_near_field(self):
        model = events(fixture("free"), "free")[1][1]
        p = Plan(model)
        g = p.geometry()
        abc = p.solve(g)[3]
        for points in ([[0, 0, 1]], [[0.0005, 0, 0]], [[0, np.nan, 0]]):
            with self.assertRaises(ValueError):
                fields(g, abc, points)
        e, h = fields(g, abc, [[0.001, 0, 0], [-0.001, 0, 0]])
        np.testing.assert_allclose(h[0], -h[1], atol=1e-12)
        self.assertAlmostEqual(e[0, 2], e[1, 2], places=10)
        with open(RESULTS / "near.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 18)
        self.assertEqual(sum(int(r["samples"]) for r in rows if r["kind"] == "E"), 399)
        for r in rows:
            self.assertLess(float(r["reference_rel"]), 1e-8 if r["kind"] == "E" else 1e-5)
            self.assertLess(float(r["refinement"]), 1e-11)

    def test_printed_rows(self):
        for name in ("half", "phased", "monopole", "copper", "loop_32", "loaded"):
            for form, root in [("fixed", MODELS.parent / "fixed"), ("free", MODELS)]:
                with self.subTest(case=name, form=form), np.load(RESULTS / (name + ".npz")) as f:
                    text = (root / (name + ".nec")).read_text()
                    result = measure(text, form, parse(text, form), f)
                    self.assertLess(result["field_rel"], 1e-4)
                    self.assertLess(result["current_rel"], 5e-5)
                    self.assertLess(result["port_rel"], 5e-6)
                    self.assertLess(result["gain_max_db"], 0.0051)

    def test_fixed_format_numbers(self):
        self.assertEqual(card_fields("GW  1   21         3", "fixed")[2][0], 3e-5)
        self.assertEqual(card_fields("EX  0    1   11    0         3", "fixed")[2][0], 3e-3)
        self.assertEqual(card_fields("EX 0 1 11 0 3", "free")[2][0], 3.0)
        self.assertEqual(fixed_real("-123-1", 3), -0.0123)
        self.assertEqual(fixed_real("23 D-1", 3), 0.0023)
        self.assertEqual(fixed_real("23.D-1", 3), 2.3)
        self.assertEqual(fixed_real("", 3), 0.0)
        for bad in ["..", "1,2", "NaN", "3_", "1D+"]:
            with self.assertRaises(ValueError):
                fixed_real(bad, 3)

    def test_coordinate_spelling(self):
        text = (MODELS / "half.nec").read_text()
        original = render(text)
        gnu = render(text, leading_zero=True)
        self.assertIn("   -.2381   .02381", original)
        self.assertIn("  -0.2381  0.02381", gnu)
        self.assertEqual(len(gnu), len(original))
        np.testing.assert_array_equal(scan(original)[1], scan(gnu)[1])
        self.assertEqual(
            sum(a != b for a, b in zip(original.splitlines(), gnu.splitlines(), strict=True)), 21
        )

    def test_table_widths(self):
        # Numeric current from the NEC manual, example 1, first segment.
        row = "     1    0    .0000    .0000   -.2143   .07143   2.3592E-03 -1.6881E-03  2.9010E-03  -35.584"
        header = " - - - CURRENTS AND LOCATION - - -\n"
        currents = scan(header + row)[1]
        np.testing.assert_allclose(currents[0], [1, 0, 0.0023592, -0.0016881])
        with self.assertRaises(ValueError):
            scan(header + row[:-1])

    def test_ellipses(self):
        a = np.array([1j, 0, 1, 1j, 1, 0])
        b = np.array([0, 1j, 1, 1, 1j, 0])
        major, minor, total, ratio, tilt, sense = polarizations(a, b, 1.0)
        np.testing.assert_allclose(ratio, [0, 0, 0, 1, 1, 0], atol=1e-12)
        np.testing.assert_allclose(tilt[2], 45)
        self.assertEqual(sense.tolist(), ["LINEAR", "LINEAR", "LINEAR", "RIGHT", "LEFT", ""])
        self.assertEqual(total[-1], -999.99)
        np.testing.assert_allclose(major[3:5], minor[3:5], atol=1e-10)

    def test_power(self):
        text = (MODELS / "loaded.nec").read_text()
        r = solve_deck(text)
        power = scan(render(text))[2]
        self.assertAlmostEqual(power["STRUCTURE LOSS"], 6 * abs(r.current[10]) ** 2, delta=1e-8)
        self.assertAlmostEqual(power["RADIATED POWER"] + power["STRUCTURE LOSS"], r.pin, delta=1e-7)

    def test_unsupported_fields(self):
        s = (MODELS / "half.nec").read_text()
        for a, b in [
            ("EX 0 1 11", "EX 0 1 22"),
            ("EX 0 1 11", "EX 0 2 11"),
            ("EX 0 1 11", "EX 0 1 0"),
            ("GE 0", "GE 0\nGE 0"),
            ("FR 0", "FR 1"),
            ("0.001", "nan"),
            ("0.001", "inf"),
            ("EX 0 1 11", "EX 0,,11"),
            ("GE 0", "GE 0\nLD 3 1 0 0"),
            ("EN", "EN 1"),
            ("EX 0", "EX 0 1 11 0 1\nEX 0"),
            ("RP 0", "XQ\nRP 0"),
        ]:
            with self.subTest(a=a, b=b), self.assertRaises(ValueError):
                parse(s.replace(a, b), "free")
        with self.assertRaises(ValueError):
            render((MODELS / "horizontal_g2.nec").read_text())

    def test_pipeline_data(self):
        with open(RESULTS / "pipeline.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 132)
        self.assertEqual(sum(int(r["directions"]) for r in rows), 450720)
        for r in rows:
            for key, limit in [
                ("port_rel", 5e-6),
                ("current_rel", 5e-5),
                ("field_rel", 1e-4),
                ("gain_max_db", 0.01),
                ("power_rel", 5e-5),
            ]:
                self.assertLess(float(r[key]), limit)
