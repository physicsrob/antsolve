import unittest

import numpy as np

from experiments.reference.deck import legacy_port, parse, read_port
from experiments.reference.engine import center_currents, normrel
from experiments.reference.external import command, compare, ports
from experiments.reference.models import MODELS, RESULTS, corpus, dipole
from experiments.tensor.wire import Plan, links


class Core(unittest.TestCase):
    def test_external_adapters(self):
        p = MODELS / "half.nec"
        self.assertEqual(command("nec2dxs", p), (["nec2dxs"], p.read_text()))
        self.assertEqual(command("nec81", p), (["nec81", str(p), "case.out"], None))
        for engine, fmt in [("onec", "original"), ("onec-nec2c", "nec2c")]:
            argv, stdin = command(engine, p)
            self.assertEqual(argv, ["onec", "-f", fmt, "-i", str(p), "-o", "case.out"])
            self.assertIsNone(stdin)
        for engine in ("nec2c", "nec2++"):
            self.assertEqual(command(engine, p), ([engine, "-i", str(p), "-o", "case.out"], None))

    def test_decks(self):
        models = dict(corpus())
        self.assertEqual(len(models), 64)
        for style, path in [("free", MODELS), ("fixed", MODELS.parent / "fixed")]:
            self.assertEqual({f.stem for f in path.glob("*.nec")}, set(models))
            for name, model in models.items():
                with self.subTest(name=name, style=style):
                    text = (path / (name + ".nec")).read_text()
                    self.assertEqual(model.deck(name, style), text)
                    copy = parse(text, style)
                    self.assertEqual(copy.sources, model.sources)
                    self.assertEqual(copy.ground, model.ground)
                    self.assertEqual(copy.ek, model.ek)
                    self.assertEqual(copy.n, model.n)
                    for u, v in zip(links(copy), links(model), strict=True):
                        np.testing.assert_array_equal(u, v)
                    self.assertAlmostEqual(copy.f, model.f, places=6)
                    for a, b in zip(copy.wires, model.wires, strict=True):
                        self.assertEqual((a.tag, a.n), (b.tag, b.n))
                        np.testing.assert_allclose(
                            [*a.a, *a.b, a.radius], [*b.a, *b.b, b.radius], atol=1e-8
                        )

    def test_parser_scope(self):
        s = dipole().deck("half")
        for bad in [
            s.replace("EN", ""),
            s + "XQ\n",
            s.replace("GE", "GX"),
            s.replace("FR 0 1", "FR 0 3"),
        ]:
            with self.assertRaises(ValueError):
                parse(bad, "free")

    def test_port_row(self):
        # Historical numeric row from the first published example. Fields abut.
        line = "     0     4 1.00000E+00 0.00000E+00 9.20585E-03-5.15474E-03 8.26979E+01 4.63060E+01 9.20585E-03-5.15474E-03 4.60292E-03"
        self.assertEqual(read_port(line)[2][4:6], [82.6979, 46.306])
        header = "- - - ANTENNA INPUT PARAMETERS - - -\n"
        self.assertEqual(list(ports(header + line)), [(0, 4, 82.6979 + 46.306j)])
        self.assertEqual(list(ports(header + line.replace("E", "D"))), [(0, 4, 82.6979 + 46.306j)])
        with np.load(RESULTS / "half.npz") as data:
            row = legacy_port(1, 11, 1.0, 1 / data["impedance"][0])
        self.assertEqual(len(row), 120)
        self.assertLess(compare("half", dipole(), header + row), 5e-6)
        with self.assertRaises(ValueError):
            compare("half", dipole(), header)

    def test_frozen_snapshots(self):
        for name, m in corpus():
            if m.n > 200:
                continue
            with self.subTest(name=name), np.load(RESULTS / (name + ".npz")) as f:
                a = dict(f)
                self.assertLess(normrel(a["matrix"] @ a["coeff"], a["rhs"]), 1e-9)
                self.assertLess(normrel(center_currents(a), a["currents"]), 1e-9)
                for v in a.values():
                    self.assertTrue(np.isfinite(v).all())

    def test_free_and_ground(self):
        for name, m in corpus():
            if m.ground == 2:
                with self.assertRaises(ValueError):
                    Plan(m)
                continue
            if m.n > 200:
                continue
            with self.subTest(name=name), np.load(RESULTS / (name + ".npz")) as ref:
                p = Plan(m)
                z, rhs, coeff, (a, _, c) = p.solve(order="legacy")
                self.assertLess(normrel(z, ref["matrix"]), 1e-8)
                self.assertLess(normrel(a + c, ref["currents"]), 1e-8)
                self.assertLess(normrel(z @ coeff, rhs), 1e-8)

    def test_translation_and_superposition(self):
        p = Plan(dict(corpus())["phased"])
        g = p.geometry()
        shift = np.array([0.5, -0.25, 1.0])
        h = p.geometry(starts=p.starts + shift, ends=p.ends + shift)
        self.assertLess(normrel(p.solve(h)[0], p.solve(g)[0]), 1e-10)
        parts = [p.solve(g, voltage=p.voltage * mask)[2] for mask in (p.idx < 21, p.idx >= 21)]
        self.assertLess(normrel(sum(parts), p.solve(g)[2]), 1e-10)
