"""Check the off-center field diagnostic without using its quadrature helpers."""

from dataclasses import replace
import unittest

import numpy as np

from tests.fixtures.wires import cases, doublet
from tests.reference.thin_wire import dyadic
from tests.reference.probes import residual
from tests.reference.rooftop import solve
from antsolve import Model, Wire
from antsolve.kernels import NEC2, Plan

SCALE = NEC2.eta / (4 * np.pi * NEC2.two_pi)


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

    def test_splitting_preserves_field_at_the_same_physical_points(self):
        # On the refined mesh the two probes coincide with segment centers.
        m = Model((Wire(1, 1, (0, 0, 0), (0, 0, 1), 0.003),), sources=((1, 1, 1),), f=50)
        p = Plan(m)
        fine = Plan(
            replace(m, wires=(replace(m.wires[0], n=2),), sources=((1, 1, 0.5), (1, 2, 0.5)))
        )
        left, right = 0.01 + 0.02j, -0.004j
        mid = (left + right) / 2
        full = residual(p, p.geometry(), endpoints=[[left, right]])
        split = residual(fine, fine.geometry(), endpoints=[[left, mid], [mid, right]], fraction=0)
        np.testing.assert_allclose(full[0], split[:, 0], atol=1e-11, rtol=1e-12)

    def test_probe_domain(self):
        p = Plan(cases()["bend"])
        g = p.geometry()
        ends = np.zeros((p.n, 2))
        with self.assertRaisesRegex(ValueError, "fraction"):
            residual(p, g, endpoints=ends, fraction=0.5)
        with self.assertRaisesRegex(ValueError, "abc or endpoints"):
            residual(p, g, endpoints=ends, abc=np.zeros((3, p.n)))
