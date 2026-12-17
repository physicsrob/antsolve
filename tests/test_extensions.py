import csv
import unittest
from dataclasses import replace

import numpy as np

from experiments.decks import BASE, assets, supplement
from experiments.reference.deck import legacy_port, parse
from experiments.reference.engine import normrel
from experiments.reference.external import compare
from experiments.reference.models import RESULTS, corpus, reflector, sloped
from experiments.reference.nbs import PREFIX, decks
from experiments.tensor.ground_array import reflected_rods
from experiments.tensor.halfspace import solve
from experiments.tensor.wire import Plan, links


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


class Packages(unittest.TestCase):
    def test_payloads(self):
        suites = (dict(assets()), dict(supplement()))
        self.assertEqual(list(map(len, suites)), [176, 16])
        for files in suites:
            for k, raw in files.items():
                self.assertTrue(k.endswith((".nec", ".md", ".csv")))
                self.assertNotIn("..", k)
                self.assertFalse(k.startswith("/"))
                content = raw.decode()
                for private in ("/home/", ".build/", ".venv/"):
                    self.assertNotIn(private, content)
                if k.endswith(".nec"):
                    self.assertLessEqual(max(map(len, content.splitlines())), 80)

    def test_ports(self):
        rows = read(BASE / "checks.csv")
        self.assertEqual(len(rows), 132)
        for name, m in corpus():
            for style in ["free", "fixed"]:
                ref = [r for r in rows if r["name"] == name and r["style"] == style]
                self.assertEqual(len(ref), len(m.sources))
                header = " - - ANTENNA INPUT PARAMETERS - -\n"
                report = []
                for r, (tag, local, v) in zip(ref, m.sources, strict=True):
                    self.assertEqual((int(r["tag"]), int(r["local"])), (tag, local))
                    current = complex(float(r["I_re"]), float(r["I_im"]))
                    z = complex(float(r["R_ohm"]), float(r["X_ohm"]))
                    self.assertLess(abs(v - current * z), 1e-9)
                    self.assertAlmostEqual(
                        (v * current.conjugate()).real / 2, float(r["P_W"]), places=10
                    )
                    report.append(legacy_port(tag, int(r["segment"]), v, current))
                # Consume reversed EX rows, as an external reader should.
                self.assertLess(compare(name, m, header + "\n".join(reversed(report)), style), 5e-6)

    def test_measurements(self):
        rows = read(PREFIX / "nbs.csv")
        self.assertEqual(len(rows), 102)
        nominal = [r for r in rows if r["scenario"] == "nominal"]
        self.assertEqual(len(nominal), 6)
        for r in nominal:
            self.assertLess(abs(float(r["gain_delta_db"])), 1e-8)
            self.assertLess(float(r["port_rel"]), 1e-8)
            self.assertLess(abs(float(r["difference_db"])), 0.5)
        # Do not quietly discard the pattern discrepancy.
        self.assertGreater(float(nominal[0]["H_deg"]) - float(nominal[0]["NBS_H_deg"]), 15)
        for name, job in decks():
            for style in ["free", "fixed"]:
                m = parse((PREFIX / style / (name + ".nec")).read_text(), style)
                self.assertEqual(m.n, job.n)
                self.assertEqual(m.sources, job.sources)
                for u, v in zip(links(m), links(job), strict=True):
                    np.testing.assert_array_equal(u, v)
                for a, b in zip(m.wires, job.wires, strict=True):
                    np.testing.assert_allclose(
                        [*a.a, *a.b, a.radius],
                        [*b.a, *b.b, b.radius],
                        rtol=0,
                        atol=5e-7 if style == "free" else 5e-9,
                    )


def pec(plan):
    g = plan.geometry()
    a, b, c = plan.interactions(g, slice(None), order=16, image=True)
    return sum(
        a[:, idx] * aa + b[:, idx] * bb + c[:, idx] * cc for idx, aa, bb, cc in plan.basis(g)
    )


class Ground(unittest.TestCase):
    def test_single_image(self):
        for a in (0, 45, 90):
            m = sloped(a, 0.45, -1)
            actual = solve(m, pec=True)[2]
            p = Plan(m, kh=None)
            self.assertLess(normrel(actual, pec(p)), 1e-8)
            with self.assertRaises(ValueError):
                solve(replace(m, ground=1))

    def test_rod_image(self):
        p = Plan(reflector(7, 11, 0.2, -1), kh=None)
        got, n, distinct = reflected_rods(
            p, p.geometry(), dict(source_nodes=8, order=16, tail=40), pec=True
        )
        self.assertLess(distinct, p.n**2)
        self.assertLess(n, 8**2)
        self.assertLess(normrel(got, pec(p)), 1e-10)

    def test_convergence(self):
        data = read(RESULTS / "spectral.csv")
        self.assertEqual(len(data), 27)
        self.assertLess(max(float(r["refine_rel"]) for r in data), 2e-7)
        self.assertLess(max(float(r["pec_image_rel"]) for r in data), 2e-9)
        self.assertLess(max(float(r["gn2_rel"]) for r in data), 0.015)
        self.assertGreater(max(float(r["simple_rel"]) for r in data), 10)
        rows = read(RESULTS / "ground_boundary.csv")
        near = {
            r["method"]: float(r["change_ohm"])
            for r in rows
            if float(r["offset_m"]) == 0 and float(r["step_m"]) == 1e-8
        }
        self.assertGreater(near["gn2_no_kh"], 0.04)
        self.assertLess(near["spectral"], 1e-5)
        ground = read(RESULTS / "ground_fields.csv")
        large = read(RESULTS / "ground_array.csv")
        frozen = [r for r in ground + large if r["mode"] == "frozen"]
        self.assertEqual(len(frozen), 5)
        self.assertLess(max(float(r["field_rel"]) for r in frozen), 1e-9)
        self.assertLess(float(large[-1]["refine_cur_rel"]), 1e-9)
        self.assertGreater(float(large[-1]["gain_max_db"]), 1.0)
        self.assertLess(float(large[-1]["gain_max_10db"]), 0.04)
