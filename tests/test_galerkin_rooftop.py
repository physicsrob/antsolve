"""Check the standalone rooftop reactions independently of the NEC operator."""

from dataclasses import replace
import math
import unittest

import numpy as np
import torch

from compatibility.validation.ladder import doublet
from compatibility.validation.mesh.fixtures import cases
from experiments.galerkin.rooftop import projection, segment_blocks, solve
from antsolve import Model, Wire
from antsolve.kernels import NEC2, Plan


class RooftopTests(unittest.TestCase):
    def test_static_primitives_and_first_radiation_term(self):
        # h/a = 2000, a short perpendicular neighbor, a close parallel and a
        # collinear neighbor. Take the limit k h -> 0 by increasing wavelength.
        a, h, b, d = 0.001, 2.0, 0.05, 0.0025
        wires = (
            Wire(1, 1, (0, 0, 0), (h, 0, 0), a),
            Wire(2, 1, (h, 0, 0), (2 * h, 0, 0), a),
            Wire(3, 1, (0, d, 0), (h, d, 0), a),
            Wire(4, 1, (0, 0, 0), (0, 0, b), a),
        )
        plan = Plan(Model(wires, sources=(), f=1e-6))
        g = plan.geometry()
        blocks = segment_blocks(plan, g)[0]

        def primitive(x, r):
            return x * math.asinh(x / r) - math.hypot(x, r) + r

        corner = (
            h * math.asinh(b / math.hypot(h, a))
            + b * math.asinh(h / math.hypot(b, a))
            - a * math.atan(h * b / (a * math.hypot(h, b, a)))
        )
        integrals = np.array(
            [
                2 * primitive(h, a) / h**2,
                (primitive(2 * h, a) - 2 * primitive(h, a)) / h**2,
                2 * primitive(h, math.hypot(a, d)) / h**2,
                corner / (h * b),
            ]
        )
        signs = np.array([[-1, 1], [1, -1]])
        scale = NEC2.eta / (4 * math.pi)
        expected = (integrals[:, None, None] * float(g.wavelength) / NEC2.two_pi) * signs
        np.testing.assert_allclose(blocks.imag / scale, expected, rtol=3e-13)
        np.testing.assert_allclose(
            blocks.real / scale, np.tile(signs, (4, 1, 1)), atol=3e-13, rtol=0
        )

    def test_finite_frequency_skew_pairs_against_direct_tensor_rule(self):
        # Separated rods, no narrow peaks. Independently integrate all four
        # endpoint reactions to test the vector term and the endpoint ordering.
        wires = (
            Wire(1, 1, (0, 0, 0), (0.11, 0.02, 0.0), 0.0007),
            Wire(2, 1, (0.05, 0.07, 0.02), (0.01, 0.15, 0.03), 0.0007),
            Wire(3, 1, (0.6, -0.5, 0.1), (0.74, -0.48, 0.04), 0.0007),
        )
        p = Plan(Model(wires, sources=(), f=NEC2.speed_mhz))
        matrix = segment_blocks(p, p.geometry()).numpy()
        u, weights = np.polynomial.legendre.leggauss(48)
        shape = np.column_stack((1 - u, 1 + u)) / 2
        points = [shape @ np.array([w.a, w.b]) for w in wires]
        spans = [np.subtract(w.b, w.a) for w in wires]
        k = NEC2.two_pi
        for j in (1, 2):
            offset = points[0][:, None] - points[j][None, :]
            r = np.sqrt((offset**2).sum(-1) + wires[0].radius ** 2)
            green = np.outer(weights, weights) / 4 * np.exp(-1j * k * r) / r
            for a, b in np.ndindex(2, 2):
                vector = k**2 * np.dot(spans[0], spans[j]) * np.outer(shape[:, a], shape[:, b])
                integral = np.sum(green * (vector - (-1) ** (a + b)))
                expected = 1j * NEC2.eta / (4 * math.pi * k) * integral
                self.assertLess(abs(matrix[0, j, a, b] - expected), 1e-11)
        np.testing.assert_array_equal(matrix, matrix.transpose(1, 0, 3, 2))

    def test_open_tips_joint_signs_and_drive(self):
        wires = (
            Wire(1, 1, (0, 0, 0), (0.1, 0, 0), 0.001),
            Wire(2, 2, (0.1, 0.2, 0), (0.1, 0, 0), 0.001),
        )
        # A 1 V gap straddles a bend where both local segments end.
        p = Plan(Model(wires, sources=((1, 1, 0.5), (2, 2, -0.5)), f=150.0))
        expected = [[0, 0], [1, 0], [0, 0], [0, 1], [0, 1], [-1, 0]]
        np.testing.assert_array_equal(projection(p), expected)
        q = solve(p, p.geometry())
        np.testing.assert_allclose(q.rhs, [0.5, -0.25])
        torch.testing.assert_close(q.matrix @ q.coeff, q.rhs)
        torch.testing.assert_close(q.mean, q.endpoints.mean(-1))
        torch.testing.assert_close(q.feed_current, torch.vdot(q.rhs, q.coeff))
        for field in (q.matrix, q.rhs, q.coeff, q.endpoints, q.feed_current):
            self.assertEqual(field.dtype, torch.complex128)

    def test_order_convergence_on_connected_doublet(self):
        p = Plan(doublet(5, 7, spacing=0.05))
        g = p.geometry()
        self.assertEqual(projection(p).shape, (2 * p.n, p.n - 1))
        default, high = solve(p, g), solve(p, g, order=18)
        torch.testing.assert_close(default.matrix, high.matrix, rtol=1e-12, atol=5e-10)
        self.assertLess(abs(1 / default.feed_current - 1 / high.feed_current), 2e-9)

    def test_exact_restriction_after_bisection(self):
        # Every coarse linear rooftop lives in the refined trial and test
        # spaces. Restriction must reproduce both integrals and drive exactly.
        m = doublet(2, 3, spacing=0.05)
        split = replace(
            m,
            wires=tuple(replace(w, n=2 * w.n) for w in m.wires),
            sources=((5, 1, 0.5), (5, 2, 0.5)),
        )
        p, fine = Plan(m), Plan(split)
        a, b = solve(p, p.geometry()), solve(fine, fine.geometry())
        left, right = projection(p).reshape(p.n, 2, -1).unbind(1)
        mid = (left + right) / 2
        children = torch.stack((left, mid, mid, right), 1).flatten(0, 1)
        # Two local endpoint values represent each joint, so P.T @ P = 2 I.
        prolong = projection(fine).T @ children / 2
        torch.testing.assert_close(a.rhs, prolong.T @ b.rhs, rtol=0, atol=0)
        torch.testing.assert_close(a.matrix, prolong.T @ b.matrix @ prolong, rtol=1e-12, atol=5e-10)

    def test_rigid_motion_and_orientation_reversal(self):
        m = cases()["parallel_lines"]
        a = Plan(m)
        base = solve(a, a.geometry())
        rotation = np.array([[0.6, 0, 0.8], [0, 1, 0], [-0.8, 0, 0.6]])

        def move(x):
            return tuple(rotation @ x + [1, -2, 3])

        first, second = m.wires
        wires = (
            replace(first, a=move(first.a), b=move(first.b)),
            replace(second, a=move(second.b), b=move(second.a)),
        )
        b = Plan(replace(m, wires=wires))
        result = solve(b, b.geometry())
        n = first.n
        torch.testing.assert_close(result.endpoints[:n], base.endpoints[:n], rtol=1e-10, atol=1e-12)
        torch.testing.assert_close(
            result.endpoints[n:], -base.endpoints[n:].flip((0, 1)), rtol=1e-10, atol=1e-12
        )

    def test_bend_angle_gradient(self):
        p = Plan(cases()["bend"])

        def impedance(theta):
            tip = 0.246 * torch.stack((theta.sin(), theta * 0, theta.cos()))
            geometry = p.geometry(ends=torch.stack((p.ends[0], tip)))
            return 1 / solve(p, geometry).feed_current

        theta = torch.tensor(1.2, dtype=torch.float64, requires_grad=True)
        z = impedance(theta)
        gradient = torch.complex(
            torch.autograd.grad(z.real, theta, retain_graph=True)[0],
            torch.autograd.grad(z.imag, theta)[0],
        )
        h = 1e-4
        with torch.no_grad():
            expected = (impedance(theta + h) - impedance(theta - h)) / (2 * h)
        torch.testing.assert_close(gradient, expected, rtol=1e-7, atol=1e-8)

    def test_unsupported_configurations(self):
        m = cases()["bend"]
        w, v = m.wires
        isolated = Plan(Model((replace(w, n=1),), sources=((1, 1, 1.0),), f=150))
        with self.assertRaisesRegex(ValueError, "interior joint"):
            solve(isolated, isolated.geometry())
        with self.assertRaisesRegex(ValueError, "degree two"):
            projection(Plan(replace(m, wires=(*m.wires, replace(w, tag=3, a=(0, 1, 0))))))
        with self.assertRaisesRegex(ValueError, "free space"):
            projection(Plan(replace(m, ground=0)))
        with self.assertRaisesRegex(ValueError, "unloaded"):
            projection(Plan(replace(m, loads=((5, 0, 0, 0, 1e6, 0, 0),))))
        p = Plan(replace(m, wires=(w, replace(v, radius=0.002))))
        with self.assertRaisesRegex(ValueError, "uniform radius"):
            solve(p, p.geometry())
        with self.assertRaisesRegex(ValueError, "unbatched"):
            solve(p, p.geometry(frequency_hz=[150e6, 300e6]))
