"""Check the off-center field diagnostic without using its quadrature helpers."""

from dataclasses import replace
import unittest

import numpy as np

from compatibility.validation.ladder import doublet
from compatibility.validation.mesh.fixtures import cases
from compatibility.validation.mesh.thin_wire import dyadic
from experiments.galerkin.probes import residual
from experiments.galerkin.rooftop import solve
from antsolve import Model, Wire
from antsolve.kernels import NEC2, Plan

K = NEC2.two_pi
SCALE = NEC2.eta / (4 * np.pi * K)


class ProbeTests(unittest.TestCase):
    def test_legacy_sine_currents_against_direct_dyadic(self):
        models = cases()
        for m in (models["half"], models["bend"], doublet(5, 7, spacing=0.05)):
            p = Plan(m)
            g = p.geometry()
            abc = p.solve(g)[-1]
            v = residual(p, g, abc=abc)
            self.assertEqual(v.shape, (p.n, 2))
            self.assertEqual(v.dtype, np.complex128)
            direction = g.direction.numpy()
            for side, frac in enumerate((-0.25, 0.25)):
                points = g.center.numpy() + frac * g.length.numpy()[:, None] * direction
                field = dyadic(g, abc, points, 28, centers=True).sum(1)
                axial = (field * direction).sum(1) * SCALE / NEC2.field_scale
                np.testing.assert_allclose(v[:, side], axial - p.rhs(g).numpy(), atol=1e-8, rtol=0)
            center = residual(p, g, abc=abc, fraction=0)
            self.assertLess(abs(center).max(), 1e-4)
            self.assertGreater(abs(v).max(), 0.1)

    def test_integrated_bend_residual_is_orthogonal_to_rooftop(self):
        wires = (
            Wire(1, 1, (0, 0, -0.08), (0, 0, 0), 0.006),
            Wire(2, 1, (0, 0, 0), (0.1, 0, 0), 0.006),
        )
        p = Plan(Model(wires, sources=((1, 1, 1),), f=200))
        g = p.geometry()
        endpoints = solve(p, g).endpoints
        t, weights = np.polynomial.legendre.leggauss(32)
        projected = 0j
        for s, w in zip((t + 1) / 4, weights / 4, strict=True):
            field = residual(p, g, endpoints=endpoints, fraction=s)
            rooftop = [[0.5 - s, 0.5 + s], [0.5 + s, 0.5 - s]]
            projected += w * np.sum(field * rooftop * g.length.numpy()[:, None])
        self.assertLess(abs(projected * g.wavelength.item()), 1e-11)

    def test_parallel_tubes_against_independent_angular_dyadic(self):
        # Only the second wire carries current. Reverse that wire and sample
        # the two rings independently at the smallest supported separation.
        a = 0.01
        wires = (
            Wire(1, 1, (0, 0, -0.03), (0, 0, 0.03), a),
            Wire(2, 1, (4 * a, 0, 0.035), (4 * a, 0, -0.025), a),
        )
        p = Plan(Model(wires, sources=(), f=200))
        g = p.geometry()
        ends = np.array([[0, 0], [1.1 + 0.4j, 0.2 - 0.4j]])
        actual = residual(p, g, endpoints=ends, tube=True)[0]
        lam = g.wavelength.item()
        rings = [a * np.exp(2j * np.pi * np.arange(n) / n) for n in (64, 65)]
        distance = abs(rings[0][:, None] - 4 * a - rings[1]) / lam
        t, w = np.polynomial.legendre.leggauss(64)
        current = np.column_stack((1 - t, 1 + t)) @ ends[1] / 2
        for side, z in enumerate((-0.015, 0.015)):
            dz = (z - (0.005 - 0.03 * t)) / lam
            r = np.hypot(dz, distance[..., None])
            q = K * r
            alpha, beta = q**2 - 1 - 1j * q, 3 + 3j * q - q**2
            dyad = -np.exp(-1j * q) * (alpha + beta * (dz / r) ** 2) / r**3
            expected = -1j * SCALE / lam * (dyad.mean((0, 1)) @ (current * w)) * 0.03 / lam
            np.testing.assert_allclose(actual[side], expected, rtol=2e-12)

    def test_self_tube_static_limit(self):
        # For a constant current the leading reactive field is a difference
        # of axial Green derivatives at the two ends. Use metres throughout.
        theta = (np.arange(8192) + 0.5) * np.pi / (2 * 8192)
        for ratio in (0.2, 2, 10, 20000):
            a = 1 / ratio
            p = Plan(Model((Wire(1, 1, (0, 0, 0), (0, 0, 1), a),), sources=(), f=1e-7))
            g = p.geometry()
            v = residual(p, g, endpoints=[[1, 1]], tube=True)
            rho = 2 * a * np.sin(theta)
            static = sum(np.mean(x / np.hypot(x, rho) ** 3) for x in (0.25, 0.75))
            np.testing.assert_allclose(v / (1j * SCALE * g.wavelength.item()), static, rtol=1e-12)

    def test_self_tube_at_finite_frequency_by_static_subtraction(self):
        # One wavelength is one metre. Split the source at the probe.
        # Integrate 1/R analytically, then use ordinary axial coordinates
        # on the bounded remainder (exp(-jkR)-1)/R.
        a = 0.005
        p = Plan(Model((Wire(1, 1, (0, 0, 0), (0, 0, 0.2), a),), sources=(), f=NEC2.speed_mhz))
        actual = residual(p, p.geometry(), endpoints=[[1, 1]], tube=True)
        t, w = np.polynomial.legendre.leggauss(96)
        t, w = (t + 1) / 2, w / 2
        rho = 2 * a * np.sin(np.pi / 2 * t)
        field = 0j
        for length in (0.05, 0.15):
            edge = np.hypot(length, rho)
            # The exact angular average of log(rho) is log(a).
            static = np.log((length + edge) / a)
            r = np.hypot(rho[:, None], length * t**2)
            remainder = (np.expm1(-1j * K * r) / r) @ (w * 2 * length * t)
            derivative = -(1 + 1j * K * edge) * np.exp(-1j * K * edge) / edge**3
            field += w @ (K**2 * (static + remainder) + length * derivative)
        np.testing.assert_allclose(actual, -1j * SCALE * field, rtol=2e-12)

    def test_splitting_preserves_field_at_the_same_physical_points(self):
        # On the refined mesh the two probes coincide with segment centers.
        m = Model((Wire(1, 1, (0, 0, 0), (0, 0, 1), 0.003),), sources=((1, 1, 1),), f=50)
        p = Plan(m)
        fine = Plan(
            replace(m, wires=(replace(m.wires[0], n=2),), sources=((1, 1, 0.5), (1, 2, 0.5)))
        )
        left, right = 0.01 + 0.02j, -0.004j
        mid = (left + right) / 2
        for tube in (False, True):
            full = residual(p, p.geometry(), endpoints=[[left, right]], tube=tube)
            split = residual(
                fine,
                fine.geometry(),
                endpoints=[[left, mid], [mid, right]],
                fraction=0,
                tube=tube,
            )
            np.testing.assert_allclose(full[0], split[:, 0], atol=1e-11, rtol=1e-12)

    def test_probe_domain(self):
        m = cases()["bend"]
        p = Plan(m)
        g = p.geometry()
        ends = np.zeros((p.n, 2))
        with self.assertRaisesRegex(ValueError, "parallel"):
            residual(p, g, endpoints=ends, tube=True)
        with self.assertRaisesRegex(ValueError, "fraction"):
            residual(p, g, endpoints=ends, fraction=0.5)
        with self.assertRaisesRegex(ValueError, "endpoints"):
            residual(p, g, abc=np.zeros((3, p.n)), tube=True)
        with self.assertRaisesRegex(ValueError, "abc or endpoints"):
            residual(p, g, endpoints=ends, abc=np.zeros((3, p.n)))
        w, _ = m.wires
        close = replace(w, a=(0.003, 0, -0.25), b=(0.003, 0, 0), tag=2)
        p = Plan(replace(m, wires=(w, close)))
        with self.assertRaisesRegex(ValueError, "four radii"):
            residual(p, p.geometry(), endpoints=ends, tube=True)
