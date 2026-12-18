"""Live geometric, reciprocity and radiation checks independent of the saved study."""

from dataclasses import replace
from importlib.util import find_spec
from math import pi
import unittest

import numpy as np

from . import fields, geometry

if find_spec("scipy"):
    from . import common, local, reaction, surface


class Shapes(unittest.TestCase):
    def test_continuous_transport_and_work(self):
        for q in (1, 2):
            for radius in (0.002, 0.01, 0.02):
                for factory in (geometry.bend, geometry.doublet):
                    t = factory(q, radius, move=True)
                    p, u, e, f = t.frame(np.arange(t.n), 1)
                    for start, end in zip(t.frame(np.arange(t.n), 0), (p, u, e, f), strict=True):
                        np.testing.assert_allclose(start[1:], end[:-1], atol=7e-15, rtol=0)
                    np.testing.assert_allclose(np.cross(u, e), f, atol=1e-15)
                    np.testing.assert_allclose(np.linalg.norm(f, axis=1), 1, atol=1e-15)
                    self.assertAlmostEqual(t.drive @ t.length, 1)
                    driven = t.drive > 0
                    self.assertFalse(t.curvature[driven].any())
                    if factory is geometry.bend:
                        self.assertAlmostEqual(t.length.sum(), 0.50 - (2 - pi / 2) * radius)
                        np.testing.assert_allclose(t.origin[driven][0], [0, 0, -0.05])
                        np.testing.assert_allclose(p[driven][-1], [0, 0, -0.025])
                    else:
                        self.assertAlmostEqual(
                            t.length.sum(), 48.05 - 2 * (2 - pi / 2) * (radius + 0.005)
                        )
                        np.testing.assert_allclose(t.origin[driven][0], [0, -0.02, 1], atol=2e-14)
                        np.testing.assert_allclose(p[driven][-1], [0, 0.02, 1], atol=2e-14)
                        np.testing.assert_allclose(t.length, t.length[::-1], atol=1e-14)

    def test_cut_motion_and_reach_exchange(self):
        for factory, expected in [(geometry.bend, 4), (geometry.doublet, 8)]:
            a = factory(2)
            b = factory(2, move=True)
            self.assertEqual(a.n, b.n)
            self.assertEqual((abs(a.length - b.length) > 1e-12).sum(), expected)
            np.testing.assert_allclose(a.origin[a.drive > 0], b.origin[b.drive > 0])
        line = geometry.doublet(exchange=1)
        self.assertAlmostEqual(line.origin[0, 0], -9.0)
        self.assertAlmostEqual(line.frame(-1, 1)[0][0], 11.0)
        with self.assertRaises(ValueError):
            geometry.bend(radius=geometry.A)


@unittest.skipUnless(find_spec("scipy"), "surface solver uses SciPy")
class Sheets(unittest.TestCase):
    def test_ring_and_cylinder_reductions(self):
        loop = surface.solve(surface.integrate(geometry.ring(0.002), 4))
        self.assertLess(abs(loop.z - complex(1.47037742e-6, 2.89568017945)), 3e-8)
        self.assertLess(abs(loop.hoop).max(), 5e-10)
        self.assertLess(abs(loop.axial - loop.axial[0, 0]).max(), 1e-10)
        cylinder = surface.integrate(geometry.straight(), 1)
        axial = surface.solve(cylinder, 0, quadratic=False)
        self.assertLess(abs(axial.z - complex(84.8430202055, 49.1043827228)), 1e-6)
        full = surface.solve(cylinder, 1)
        self.assertLess(abs(full.z - surface.solve(cylinder, 0).z), 1e-9)
        self.assertLess(abs(full.axial[..., 1:]).max(), 1e-12)
        self.assertLess(abs(full.z - complex(85.01333566, 49.35752882)), 0.07)

    def test_rotation_of_angular_coordinates(self):
        t = geometry.bend(radius=0.002)
        c, s = np.cos(0.37), np.sin(0.37)
        rotated = replace(
            t,
            e1=c * t.e1 + s * t.e2,
            e2=c * t.e2 - s * t.e1,
            curvature=t.curvature @ np.array([[c, -s], [s, c]]),
        )
        orig = surface.solve(surface.integrate(t, 2))
        other = surface.solve(surface.integrate(rotated, 2))
        self.assertLess(abs(other.z - orig.z), 1e-8)
        np.testing.assert_allclose(fields.turn(orig)[1], fields.turn(other)[1], atol=1e-9)
        e1 = fields.measure(orig, polar=6)[1]
        e2 = fields.measure(other, polar=6)[1]
        np.testing.assert_allclose(e1, e2, atol=2e-10)

    def test_open_and_closed_power(self):
        for tube in (geometry.ring(), geometry.bend(), geometry.doublet()):
            sol = surface.solve(surface.integrate(tube, 1))
            metrics, _ = fields.measure(sol)
            self.assertLess(abs(metrics["defect_pp"]), 1e-7)
            self.assertLess(sol.residual, 1.0e-9)
            self.assertLess(abs(sol.weak.sum() * sol.z.conjugate() - 1), 1e-9)
            if (tube.joint < 0).any():
                np.testing.assert_array_equal(sol.axial[tube.joint < 0], 0.0)
                np.testing.assert_array_equal(sol.axial[:-1, 1], sol.axial[1:, 0])
                integrated = local._divergence(sol)[:, 0] @ tube.length
                self.assertLess(abs(integrated), 1e-14)

    def test_nested_reaction_and_restrictions(self):
        tube = geometry.bend()
        pairs = surface.integrate(tube, 2)
        bottom = surface.solve(pairs, 0)
        top = surface.solve(pairs, 2)
        pieces = reaction.angular_shift(pairs, bottom, top)
        self.assertLess(abs(pieces.sum() - (top.z - bottom.z)), 1e-9)
        limited = surface.solve(pairs, 2, angular_panels=np.zeros(tube.n, bool))
        self.assertLess(abs(limited.z - bottom.z), 1e-10)
        enabled = reaction.partitions(tube, "bend")["turn"]
        turn = surface.solve(pairs, 2, angular_panels=enabled)
        np.testing.assert_array_equal(turn.axial[~enabled, :, 1:], 0.0)
        np.testing.assert_array_equal(turn.hoop[~enabled], 0.0)
        self.assertLess(abs(turn.z - top.z), 0.015)
        self.assertLess(abs(reaction.fixed_current(pairs, top) - 1 / top.z), 1e-10)
        with self.assertRaises(ValueError):
            surface.solve(pairs, 3)

    def test_reciprocal_sensitivity(self):
        first, second, *_ = reaction.derivative("bend", 1, 1, 1)
        self.assertLess(second["gap_ohm_m"], 0.3 * first["gap_ohm_m"])
        self.assertGreater(second["fixed_dx_ohm_m"], 3000)

    def test_unequal_arms_excite_common_current(self):
        row = list(common.experiment(1, 1.0, 1, 1))[-1]
        self.assertLess(abs(row["r_ohm"] - row["reversed_r_ohm"]), 1e-7)
        self.assertLess(abs(row["cm8_imag_a"] + row["reversed_cm8_imag_a"]), 1e-11)
        self.assertGreater(row["cm_dm_ratio"], 0.22)
        self.assertLess(row["mirror_pattern_rel"], 1e-9)
