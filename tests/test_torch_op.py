import csv
import unittest

import numpy as np
import torch

from experiments.gradients.study import axial_geometry, var
from experiments.linear_algebra.scale import rods
from experiments.reference.models import RESULTS, corpus, dipole
from experiments.tensor.frequency import offsets, tensor_sweep
from experiments.tensor.public_speed import tensor_result, verify
from experiments.tensor.repeated import repeated_rods
from experiments.tensor.responses import Responses
from experiments.tensor.torch_op import Fused, cpu_plan, pack, wire_fill
from experiments.tensor.torch_study import irregular
from experiments.tensor.wire import Plan


def objective(p, q, order):
    g = axial_geometry(p, q[0], q[1])
    *_, (a, _, c) = p.solve(g, order=order)
    z = 1 / (a + c)[p.feeds[0]]
    return abs((z - 50) / (z + 50)) ** 2


class Operators(unittest.TestCase):
    def test_dispatch_and_derivatives(self):
        for order in (6, "legacy"):
            p = Plan(dipole(7), "cpu", fill=Fused())
            g = p.geometry()
            s, i, w = pack(g, p.basis(g))
            args = (s.requires_grad_(), i, w.requires_grad_(), 0 if order == "legacy" else order, 1)
            torch.library.opcheck(wire_fill, args)
            self.assertTrue(
                torch.autograd.gradcheck(
                    lambda q: objective(p, q, order),
                    (var([0.475, 0.001]),),
                    eps=1e-7,
                    atol=1e-5,
                    rtol=1e-4,
                )
            )

    def test_graph(self):
        p = Plan(dipole(21), "cpu", fill=Fused())

        def loss(q):
            return objective(p, q, "legacy")

        q = var([0.475, 0.001])
        compiled = torch.compile(loss, backend="aot_eager", fullgraph=True)
        a = loss(q)
        b = compiled(q)
        torch.testing.assert_close(a, b)
        torch.testing.assert_close(torch.autograd.grad(a, q)[0], torch.autograd.grad(b, q)[0])

    def test_scope_and_indices(self):
        for key in ("horizontal_g1", "horizontal_g0", "cebik_square_1_ek1"):
            with self.assertRaises(ValueError):
                Plan(dict(corpus())[key], "cpu", fill=Fused()).solve()
        p = Plan(dipole(7), "cpu", fill=Fused())
        g = p.geometry()
        seg, idx, weights = pack(g, p.basis(g))
        for args in [
            (seg, idx + 1, weights, 0, 1),
            (seg, idx, weights, 0, 0),
            (seg, idx, weights, 5, 1),
            (seg.float(), idx, weights, 6, 1),
            (seg, idx, weights[:, :, :2], 6, 1),
            (seg * 0, idx, weights, 6, 1),
        ]:
            with self.assertRaises(ValueError):
                wire_fill(*args)
        with self.assertRaises(ValueError):
            p.solve(p.geometry(frequency=var([300e6, 301e6])))

    def test_repeated_rods(self):
        m = rods(128)
        p = Plan(m, "cpu", fill=repeated_rods)
        for order in (6, "legacy"):
            for x, y in zip(p.solve(order=order), Plan(m, "cpu").solve(order=order), strict=True):
                torch.testing.assert_close(x, y, rtol=1e-9, atol=1e-8)
        with self.assertRaises(ValueError):
            Plan(irregular(128), "cpu", fill=repeated_rods).solve()
        with self.assertRaises(ValueError):
            p.solve(p.geometry(starts=p.starts.requires_grad_()))

    def test_nonparallel_gradient(self):
        m = irregular(64)
        values = []
        for fill in (None, Fused(2)):
            p = Plan(m, "cpu", fill=fill)
            # Move the ends independently. Include direction changes and
            # complex fields, a different objective from the dipole loss.
            ends = p.ends.clone().requires_grad_()
            g = p.geometry(ends=ends)
            abc = p.solve(g, order=6)[3]
            et, ep = p.field(g, abc, p.alg.arr([1.2]), p.alg.arr([0.4]))
            loss = abs(et[0]) ** 2 + abs(ep[0]) ** 2
            values.append((loss, torch.autograd.grad(loss, ends)[0]))
        torch.testing.assert_close(*values, rtol=1e-7, atol=1e-8)


class Prepared(unittest.TestCase):
    def test_two_sources(self):
        p = cpu_plan(dict(corpus())["phased"])
        ports = Responses(p)
        phi = var([0.1, 1.2, 2.4])
        v = torch.stack((torch.ones_like(phi), torch.exp(1j * phi)), dim=-1)
        result = ports.solve(v)
        obs = ports.observe([1.2], [0.3])
        et, ep, gain = obs(result)
        self.assertEqual(tuple(gain.shape), (3, 1))
        self.assertTrue(torch.isfinite(torch.autograd.grad(gain.sum(), phi)[0]).all())
        for j, row in enumerate(v):
            excitation = p.voltage.new_zeros(p.n)
            excitation[p.feeds] = row
            abc = p.solve(voltage=excitation)[3]
            ref = p.field(p.geometry(), abc, p.alg.arr([1.2]), p.alg.arr([0.3]))
            torch.testing.assert_close((et[j], ep[j]), ref)
            torch.testing.assert_close(result.wire_current[j], abc[0] + abc[2])

    def test_invalid_circuit(self):
        p = cpu_plan(dict(corpus())["phased"])
        with self.assertRaises(ValueError):
            Responses(p, [0, 0])
        a = Responses(p)
        with self.assertRaises(ArithmeticError):
            a.solve([1.0], -a.y)
        with self.assertRaises(ValueError):
            a.observe([1.2], [0.1])(a.solve([0.0, 0.0]))

    def test_termination_gradient(self):
        from experiments.incremental.torch_ports import cut
        from experiments.reference.networks import cases

        _, job, cards = next(cases())
        controls = cut(job, cards, True)

        def zenith_cut(q):
            return controls(1 / q)[-1][:, 18]

        self.assertTrue(
            torch.autograd.gradcheck(
                zenith_cut, (var([5.0, 50.0]),), eps=1e-4, atol=1e-6, rtol=1e-5
            )
        )


class Workloads(unittest.TestCase):
    @torch.inference_mode()
    def test_single_jobs_match_snapshots(self):
        for name in ("phased", "yagi", "horizontal_g0", "monopole", "cebik_dipole_1_ek1"):
            with self.subTest(name=name), np.load(RESULTS / f"{name}.npz") as data:
                m = dict(corpus())[name]
                metrics = verify(tensor_result(m, True, 1, True), dict(data))
                self.assertLess(metrics["gain_max_db"], 1e-5)

    @torch.inference_mode()
    def test_sweep_against_individual_matrices(self):
        for name, method in [
            ("half", "offsets"),
            ("horizontal_g0", "offsets"),
            ("horizontal_g1", "offsets"),
            ("yagi", "operator"),
        ]:
            with self.subTest(name=name):
                m = dict(corpus())[name]
                step = 0.01 * m.f
                ports, hz = tensor_sweep(m, m.f, step, 5, method, 1, 3)
                p = Plan(m)
                expected = []
                for f in hz:
                    a, _, c = p.solve(p.geometry(frequency=f))[3]
                    expected.append(p.voltage[p.feeds[0]] / (a + c)[p.feeds[0]])
                np.testing.assert_allclose(ports, expected, rtol=1e-8, atol=1e-8)
                np.testing.assert_allclose(hz, (m.f + np.arange(5) * step) * 1e6, rtol=1e-13)

    def test_invalid_offset_sweeps(self):
        m = dict(corpus())
        for name in ("inverted_v", "monopole", "loaded", "thick_ek", "phased"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                tensor_sweep(m[name], 200, 0.5, 3, "offsets", 1, 3)
        p = Plan(m["horizontal_g0"], "cpu", fill=offsets)
        end = p.ends.clone()
        end[0, 2] += 0.1
        with self.assertRaises(ValueError):
            p.solve(p.geometry(frequency=p.alg.arr([7e6, 7.1e6]), ends=end))


class Evidence(unittest.TestCase):
    def test_tensor_operator(self):
        def rows(k):
            with (RESULTS / ("torch_" + k + ".csv")).open() as f:
                return list(csv.DictReader(f))

        a = rows("parity")
        self.assertEqual(len(a), 251)
        self.assertEqual(sum(r["path"] == "operator" for r in a), 151)
        for k, v in (
            ("matrix_max_rel", 1e-6),
            ("port_rel", 1e-4),
            ("current_rel", 1e-5),
            ("gain_max_db", 0.01),
        ):
            self.assertLess(max(float(r[k]) for r in a), v)
        reports = rows("listings")
        self.assertEqual(len(reports), 132)
        self.assertEqual(sum(int(r["directions"]) for r in reports), 450720)
        for key, limit in (
            ("gain_max_db", 0.01),
            ("port_rel", 5e-6),
            ("current_rel", 5e-5),
            ("field_rel", 1e-4),
        ):
            self.assertLess(max(float(r[key]) for r in reports), limit)
        for name, n in (("circuit", 16), ("networks", 24)):
            data = rows(name)
            self.assertEqual(len(data), n)
            for key in ("port_rel", "current_rel", "field_rel", "gain_max_db"):
                self.assertLess(max(float(r[key]) for r in data), 1e-6)
        slopes = rows("slopes")
        self.assertEqual(len(slopes), 9)
        self.assertLess(max(float(r["relative"]) for r in slopes), 1e-5)
        b = rows("derivatives")
        self.assertEqual(len(b), 58)
        self.assertLess(max(float(r["eager_rel"]) for r in b), 1e-7)
        self.assertLess(max(float(r["fd5_rel"]) for r in b), 1e-4)
        for r in rows("grad_cost"):
            self.assertLess(float(r["gradient_rel"]), 1e-7)
        for r in rows("timings"):
            self.assertLess(float(r["currents_rel"]), 1e-5)
            self.assertLess(float(r["impedance_rel"]), 1e-4)
            if r["pattern"] == "True":
                self.assertLess(float(r["gain_max_db"]), 0.01)
