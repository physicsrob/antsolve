import unittest

import numpy as np

from experiments.gradients.study import simple, var
from experiments.reference.engine import normrel
from experiments.reference.models import RESULTS, corpus, dipole
from experiments.tensor.compare import eval_case
from experiments.tensor.native import assemble
from experiments.tensor.wire import Plan


class Tensor(unittest.TestCase):
    def test_native(self):
        for name, m in corpus():
            if m.ground != -1 or m.ek or m.loads or m.n > 200:
                continue
            with self.subTest(name=name):
                p = Plan(m)
                g = p.geometry()
                basis = p.basis(g)
                matrix = assemble(p, g, basis, threads=2)
                self.assertLess(normrel(matrix, p.assemble(g, basis, 6)), 1e-10)

    def test_patterns(self):
        for name in [
            "half",
            "phased",
            "manual3_g0",
            "fan_5",
            "cebik_square_1_ek1",
            "copper",
            "monopole",
        ]:
            p = Plan(dict(corpus())[name], "cpu")
            with self.subTest(name=name), np.load(RESULTS / (name + ".npz")) as f:
                metrics = eval_case(p, dict(f), "legacy", tile=9)
                self.assertLess(metrics["field_rel"], 1e-8)
                self.assertLess(metrics["port_rel"], 1e-8)
                self.assertLess(metrics["gain_max_db"], 1e-5)

    def test_batched(self):
        for order in [6, "legacy", "moment"]:
            p = Plan(dipole(), "cpu", uniform=True)
            q = Plan(dipole())
            f = [250e6, 299e6, 350e6]
            g = p.geometry(p.alg.arr(f))
            z, b, x, abc = p.solve(g, order=order)
            for i, fi in enumerate(f):
                ref = q.solve(q.geometry(fi), order=order, tile=7)
                self.assertLess(normrel(z[i].numpy(), ref[0]), 1e-10)
                self.assertLess(normrel(x[i].numpy(), ref[2]), 1e-8)

    def test_adjoint(self):
        p = Plan(dipole(), "cpu")
        q = var([0.475, 0.001])
        for order in [6, "legacy", "moment"]:
            gradients = []
            for adj in [True, False]:
                value, back = simple(p, q, order, "mismatch", adj)
                gradients.append(back(value, q).numpy())
            np.testing.assert_allclose(*gradients, rtol=1e-8, atol=1e-9)
            dz = 1e-6

            def loss(delta):
                return simple(p, q + p.alg.arr([delta, 0]), order, "mismatch", False)[0].item()

            self.assertLess(abs((loss(dz) - loss(-dz)) / (2 * dz) / gradients[0][0] - 1), 1e-5)

    def test_invariants(self):
        with self.assertRaises(ValueError):
            Plan(dict(corpus())["pair"], uniform=True)
        with self.assertRaises(ValueError):
            Plan(dict(corpus())["horizontal_g2"])
