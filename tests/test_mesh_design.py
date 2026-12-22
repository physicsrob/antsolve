"""Physical invariants of the proposed design workflow on the current wire solver."""

from dataclasses import replace
import unittest

import numpy as np

from antsolve.kernels import Plan
from compatibility.validation.mesh import drive, fixtures, route


def reverse(model, index):
    """These original fixtures have one span per tag and one voltage source."""
    w = model.wires[index]
    updated = list(model.wires)
    updated[index] = replace(w, a=w.b, b=w.a)
    ((tag, segment, v),) = model.sources
    if tag == w.tag:
        segment, v = w.n + 1 - segment, -v
    return replace(model, wires=tuple(updated), sources=((tag, segment, v),))


def readouts(model):
    p = Plan(model)
    g = p.geometry()
    abc = p.solve(g)[-1]
    (i,) = p.feeds
    v = p.voltage[i].item()
    current = (abc[0] + abc[2])[i].item()
    theta, phi = np.meshgrid(np.arange(0, 181, 10), np.arange(0, 360, 15))
    field = p.field(g, abc, np.deg2rad(theta.ravel()), np.deg2rad(phi.ravel()))
    return v / current, (v * current.conjugate()).real / 2, np.stack([e.numpy() for e in field])


class MeshDesignTests(unittest.TestCase):
    def test_wire_direction_and_drive_sign(self):
        count = 0
        for name, m in fixtures.cases().items():
            base = readouts(m)
            for j in range(len(m.wires)):
                count += 1
                with self.subTest(name=name, wire=j):
                    z, power, field = readouts(reverse(m, j))
                    self.assertLess(abs(z - base[0]), 2e-5)
                    self.assertLess(abs(power - base[1]), 1e-8)
                    np.testing.assert_allclose(field, base[2], rtol=1e-6, atol=1e-6)
        self.assertEqual(count, 13)

    def test_common_mode_current_is_free_to_change(self):
        center, positive, negative = (route.midpoint_sum(x).item() for x in (0.0, 3.0, -3.0))
        self.assertLess(abs(center), 1e-12)
        self.assertGreater(abs(positive), 1e-5)
        self.assertLess(abs(positive + negative), 1e-11)

    def test_drive_work_against_direct_integration(self):
        nodes, weights = np.polynomial.legendre.leggauss(24)
        for _, kind, m in drive.drives("half"):
            if kind != "distributed":
                continue
            plan = Plan(m)
            g = plan.geometry()
            abc = plan.solve(g)[-1]
            z, pin, work = drive.work(plan, g, abc)
            a, b, c = (v.numpy() for v in abc)
            voltage = plan.voltage.numpy()
            current = a + c
            self.assertAlmostEqual(z, 1 / np.vdot(voltage, current))
            self.assertAlmostEqual(
                pin, sum((v * i.conjugate()).real / 2 for v, i in zip(voltage, current))
            )
            # Integrate the current on each driven segment against its impressed V/length.
            phase = plan.profile.pi * np.outer(nodes, g.length.numpy())
            axial = a + b * np.sin(phase) + c * np.cos(phase)
            expected = weights @ (axial @ voltage.conj()).real / 4
            self.assertAlmostEqual(work, expected, delta=1e-14)
