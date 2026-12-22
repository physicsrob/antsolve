"""Independent geometry, continuity, charge and excitation checks on circular paths."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import round as wire
from antsolve.solvers.joint.types import Currents, Port


ORIGIN, X, Y, Z = np.zeros(3), *np.eye(3)


def elbow(m=2):
    path = wire.Path(-0.03 * X, X, Y)
    path.line(0.03, 2, grading=2, drive=True).arc(0.02, Y, 3).line(0.07, 2)
    return path.port(0.002, m=m)


class Geometry(unittest.TestCase):
    def test_quarter_turn(self):
        t = elbow().surface
        u = np.linspace(0, 1, 25)
        panels = np.arange(2, 5)[:, None]
        p, tangent, e, f = t.frame(panels, u)
        theta = (panels - 2 + u) * pi / 6
        c, s, zeros = np.cos(theta), np.sin(theta), np.zeros_like(theta)
        axis = np.stack((s, 1 - c, zeros), axis=-1)
        np.testing.assert_allclose(p, 0.02 * axis, atol=2e-16)
        np.testing.assert_allclose(tangent, np.stack((c, s, zeros), axis=-1), atol=2e-15)
        np.testing.assert_allclose(e, np.stack((-s, c, zeros), axis=-1), atol=2e-15)
        np.testing.assert_array_equal(f, np.broadcast_to(Z, f.shape))
        np.testing.assert_allclose(t.frame(6, 1)[0], [0.02, 0.09, 0], atol=1e-16)

    def test_normal_metric_and_area(self):
        t = elbow().surface
        panels = np.arange(t.panels)[:, None]
        phi = np.arange(32) * (2 * pi / 32)

        def surface(u, angle):
            p, _, e, f = t.frame(panels, u)
            n = e * np.cos(angle[:, None]) + f * np.sin(angle[:, None])
            return p + t.a * n, n

        u, h = 0.37, 3e-5
        _, normal = surface(u, phi)
        ds = (surface(u + h, phi)[0] - surface(u - h, phi)[0]) / (2 * h * t.length[:, None, None])
        da = (surface(u, phi + h)[0] - surface(u, phi - h)[0]) / (2 * h)
        vector = np.cross(da, ds)
        jacobian = np.linalg.norm(vector, axis=-1)
        expected = t.a * (1 - t.a * t.curvature @ [np.cos(phi), np.sin(phi)])
        np.testing.assert_allclose(jacobian, expected, rtol=2e-9)
        np.testing.assert_allclose(vector / jacobian[..., None], normal, atol=2e-9)
        area = (2 * pi) * t.length @ jacobian.mean(axis=1)
        self.assertAlmostEqual(area / (2 * pi * t.a * (0.1 + pi * 0.01)), 1, places=9)

    def test_skew_and_large_turn(self):
        path = wire.Path(ORIGIN, 2 * X, X + Z).line(0.003, 1)
        path.arc(0.01, -X + Y - Z, 2).arc(0.006, Z + Y, 3)
        t = path.tube(0.001)
        end, tangent, e, f = t.frame(np.arange(6), 1)
        np.testing.assert_allclose(end[:-1], t.origin[1:], atol=2e-16)
        np.testing.assert_allclose(tangent[2], (-X + Y - Z) / np.sqrt(3), atol=2e-15)
        np.testing.assert_allclose(tangent[-1], (Z + Y) / np.sqrt(2), atol=2e-15)
        np.testing.assert_allclose(np.cross(e, f), tangent, atol=2e-15)

    def test_snapshot_and_validation(self):
        t = elbow().surface
        origin = t.origin.copy()
        raw = replace(t, origin=origin.view())
        raw.origin.setflags(write=False)
        fixed = wire.snapshot(raw)
        origin[:] = np.nan
        np.testing.assert_array_equal(fixed.origin, t.origin)
        for a in (t.joint, t.tangent, fixed.origin, elbow().drive):
            with self.assertRaises(ValueError):
                a.setflags(write=True)
        for malformed in (
            raw,
            replace(t, m=10),
            replace(t, a=-t.a),
            replace(t, origin=t.origin.tolist()),
            replace(t, e1=-t.e1),
            replace(t, e1=t.e2),
            replace(t, e1=t.e1[::-1]),
            replace(t, length=t.length[0]),
            replace(t, length=np.broadcast_to(0.01, 10**8)),
            replace(t, section=t.section + 1),
            replace(t, section=t.section * 0),
            replace(t, joint=-t.joint),
            replace(t, joint=t.joint.astype(float)),
            replace(t, length=t.length * 1.02),
        ):
            with self.subTest(m=malformed.m), self.assertRaises(ValueError):
                wire.snapshot(malformed)

    def test_section_geometry_used_for_clearance(self):
        # Small frame errors must stay below the clearance margin.
        t = wire.Path(ORIGIN, Y, -X).line(0.1, 2).tube(0.08)
        with self.assertRaisesRegex(ValueError, "orthonormal"):
            wire.snapshot(replace(t, e2=t.e2 * (1 + 4e-13)))
        # Each adjacent seam looks continuous in isolation. Together the
        # offsets displace the middle of a supposedly straight section.
        t = wire.Path(ORIGIN, X).line(1, 61).tube(0.01)
        z = 8e-15 * (30 - abs(np.arange(61) - 30))
        with self.assertRaisesRegex(ValueError, "continuous"):
            wire.snapshot(replace(t, origin=t.origin + z[:, None] * Z))
        # A genuine long section with rounded panel lengths stays valid.
        wire.Path(ORIGIN, X).line(0.1, 8192).tube(0.001)

    def test_path_arguments(self):
        live = torch.tensor(1.0, requires_grad=True)
        for invalid in (
            lambda: wire.Path(ORIGIN, ORIGIN),
            lambda: wire.Path(ORIGIN, Z, -Z),
            lambda: wire.Path((0, 0, True), Y),
            lambda: wire.Path((0, live, 1), Y),
            lambda: wire.Path(ORIGIN, X).line(live, 4),
            lambda: wire.Path(ORIGIN, X).line(1, True),
            lambda: wire.Path(ORIGIN, X).line(1, 100_000),
            lambda: wire.Path(ORIGIN, X).line(1, 3, grading=0),
            lambda: wire.Path(ORIGIN, X).line(1, 1, move=True),
            lambda: wire.Path(ORIGIN, X).line(1, 1, drive=1),
            lambda: wire.Path(ORIGIN, X).line(1, 1).port(0.01),
            lambda: wire.Path(1e12 * X, X).line(0.01, 1).tube(0.001),
            lambda: wire.Path(ORIGIN, X).arc(0.2, -X, 4),
            lambda: wire.Path(ORIGIN, X).arc(0.2, -X + Y, 1),
            lambda: wire.Path(ORIGIN, X).arc(0.2, Y, 2).tube(0.2),
            lambda: wire.Path(ORIGIN, X).tube(0.01),
            lambda: wire.dipole(ORIGIN, X, 0.01, 1),
            lambda: wire.dipole(ORIGIN, X, 0.01, 0.1, m=True),
        ):
            with self.subTest(case=invalid), self.assertRaises(ValueError):
                invalid()


class Clearance(unittest.TestCase):
    def test_parallel_crossing_and_rims(self):
        a = wire.Path(ORIGIN, Z).line(0.04, 2).tube(0.001)
        cross = wire.Path(-0.1 * X, X).line(0.2, 3).tube(0.001)
        for b, pos, axis in (
            (a, 0.002 * Y, Y),
            (cross, 0.02 * Z + 0.002 * Y, Y),
            (a, 0.04 * Z, Z),
            (a, -0.04 * Z, -Z),
        ):
            wire.check_separation(a, b, pos + 0.0002 * axis)
            wire.check_separation(b, a, -pos - 0.0002 * axis)
            for overlap in (0, 0.0001):
                with self.assertRaisesRegex(ValueError, "clearance"):
                    wire.check_separation(a, b, pos - overlap * axis)

    def test_orthogonal_rims(self):
        # Closest rims lie in the planes x=0 and y=d. On their shared
        # line each disk spans half-height sqrt(a^2 - d^2) along z.
        a, d = 0.001, 0.0009
        left = wire.Path(-0.04 * X, X).line(0.04, 2).tube(a)
        right = wire.Path(ORIGIN, Y).line(0.04, 2).tube(a)
        contact = d * (X + Y) + 2 * np.sqrt(a**2 - d**2) * Z
        for first, second, sign in ((left, right, 1), (right, left, -1)):
            wire.check_separation(first, second, sign * (contact + 1e-6 * Z))
            for dz in (0, -1e-6):
                with self.assertRaisesRegex(ValueError, "clearance"):
                    wire.check_separation(first, second, sign * (contact + dz * Z))

    def test_translated_turns_touch_only_at_their_interiors(self):
        # One axis reaches its highest y at the midpoint with tangent X,
        # the other its lowest y at the midpoint with tangent Z.
        r, a = 0.008, 0.001
        q = r / np.sqrt(2)
        first = wire.Path(-q * X + (q - r) * Y, X + Y).arc(r, X - Y, 1).tube(a)
        second = wire.Path((r - q) * Y - q * Z, Z - Y).arc(r, Z + Y, 1).tube(a)
        wire.check_separation(first, second, (2 * a + 1e-6) * Y)
        for gap in (0.0, -1e-6):
            with self.assertRaisesRegex(ValueError, "clearance"):
                wire.check_separation(first, second, (2 * a + gap) * Y)

    def test_inside_a_bent_section(self):
        arc = wire.Path(X, Y).arc(1, -X, 1).tube(0.01)
        post = wire.Path(-Z, Z).line(2, 1).tube(0.005)
        radial = X * np.cos(0.753) + Y * np.sin(0.753)
        for side in (-1, 1):
            for gap in (0.2, 1e-6):
                wire.check_separation(arc, post, (1 + side * (0.015 + gap)) * radial)
            for gap in (0, -0.0002):
                with self.assertRaisesRegex(ValueError, "clearance"):
                    wire.check_separation(arc, post, (1 + side * (0.015 + gap)) * radial)
        wire.check_separation(arc, arc, 0.020001 * Z)
        with self.assertRaisesRegex(ValueError, "clearance"):
            wire.check_separation(arc, arc, 0.02 * Z)

    def test_close_hairpin(self):
        # Diameter 2 mm, 0.2 mm of air between the returning legs.
        path = wire.Path(ORIGIN, Z).line(0.04, 2)
        path.arc(0.0011, X, 2).arc(0.0011, -Z, 2).line(0.04, 2)
        tube = path.tube(0.001)
        center, tangent, _, _ = tube.frame(7, 1)
        np.testing.assert_allclose(center, 0.0022 * X, atol=1e-16)
        np.testing.assert_allclose(tangent, -Z, atol=1e-16)

    def test_returning_to_the_start(self):
        path = wire.Path(X, Y).arc(1, -X, 2).arc(1, -Y, 1).arc(1, X, 2)
        path.tube(0.01)
        path.arc(1, Y, 3)
        with self.assertRaisesRegex(ValueError, "clearance"):
            path.tube(0.01)
        # The final straight crosses the first in its interior.
        path = wire.Path(-X, X).line(2, 1)
        path.arc(0.1, Y, 1).arc(0.1, -X, 1).line(0.9, 1).arc(0.1, -Y, 1)
        with self.assertRaisesRegex(ValueError, "clearance"):
            path.line(1, 1).tube(0.01)


class CurrentsAndCharge(unittest.TestCase):
    def test_angular_continuity_and_divergence(self):
        rng = np.random.default_rng(57)
        k = 1.7
        for m in (0, 1, 3, 9):
            t = elbow(m).surface
            p = 2 * m + 1
            v, d = wire.maps(t, k)
            j = rng.normal(size=t.n) + 1j * rng.normal(size=t.n)
            field = (v @ j).reshape(t.panels, 3 * p + 1)
            left, right, hoop = np.split(field[:, :-1], 3, axis=1)
            bubble = field[:, -1, None]
            charge = (d @ j).reshape(t.panels, p + 1)
            np.testing.assert_array_equal(left[0], 0)
            np.testing.assert_array_equal(right[-1], 0)
            np.testing.assert_array_equal(left[1:], right[:-1])
            # The constant charge moment integrates to zero for all currents.
            np.testing.assert_allclose(t.length @ d[:: p + 1], 0, atol=2e-14)
            phi = 2 * pi * np.arange(4 * m + 5) / (4 * m + 5)
            basis, deriv = [np.ones_like(phi)], [np.zeros_like(phi)]
            for b in range(1, m + 1):
                c, s = np.cos(b * phi), np.sin(b * phi)
                basis.extend((c, s))
                deriv.extend((-b * s, b * c))
            for u in (0.0, 0.37, 1.0):
                ds = ((right - left) @ basis + 4 * (1 - 2 * u) * bubble) / t.length[:, None]
                da = hoop @ deriv / t.a
                divergence = k * (charge[:, :-1] @ basis + (1 - 2 * u) * charge[:, -1, None])
                np.testing.assert_allclose(ds + da, divergence, rtol=2e-11, atol=5e-12)
                axial = ((1 - u) * left + u * right) @ basis + 4 * u * (1 - u) * bubble
                body = Currents(t, torch.zeros(3), torch.tensor(j))
                rings = wire.current(body, np.arange(t.panels), u)
                np.testing.assert_allclose(axial.mean(axis=1), rings.numpy(), atol=5e-15)

    def test_conjugate_current_and_gradient(self):
        fixed = elbow()
        t = fixed.surface
        j = torch.linspace(-1, 2, t.n, dtype=torch.complex128).requires_grad_()
        body = Currents(t, torch.zeros(3), j)
        gauss = (1 + np.array([-1, 1]) / np.sqrt(3)) / 2
        sampled = wire.current(body, np.arange(t.panels)[:, None], gauss)
        for port in (fixed, Port(t, np.full(t.panels, 1 / t.length.sum()))):
            weight = port.drive * t.length
            integrated = (torch.tensor(weight) * sampled.mean(dim=1)).sum()
            tested = torch.tensor(wire.drive(port), dtype=j.dtype)
            torch.testing.assert_close(integrated, tested @ j)
            (grad,) = torch.autograd.grad(integrated.real, j, retain_graph=True)
            torch.testing.assert_close(grad, tested)
        for panel, u in [(-1, 0.0), (t.panels, 0.0), ([1, True], 0.0), (0, [0.0, 1.1])]:
            with self.assertRaises(ValueError):
                wire.current(body, panel, u)

    def test_straight_drive_and_sparse_storage(self):
        port = wire.dipole(-0.25 * Z, 0.25 * Z, 0.001, 0.02, arm=7, parts=3, m=9)
        t = port.surface
        np.testing.assert_array_equal(port.drive > 0, t.section == 1)
        self.assertAlmostEqual(t.length @ port.drive, 1)
        np.testing.assert_allclose(t.origin[[7, 10]], [-0.01 * Z, 0.01 * Z], atol=2e-16)
        for row, col, val in wire.triplets(t, 6.27):
            self.assertEqual(row.dtype, np.int32)
            self.assertEqual(col.dtype, np.int32)
            self.assertEqual(val.dtype, np.float64)
            self.assertTrue(all(x.flags.c_contiguous for x in (row, col, val)))
            self.assertEqual(len(set(zip(row, col, strict=True))), len(val))
        for k in (0, np.nan, True, 1j):
            with self.assertRaises(ValueError):
                wire.triplets(t, k)
        large = wire.Path(ORIGIN, X).line(1.0, 1024).tube(0.001, m=9)
        large = replace(large, m=np.uint8(9))
        with self.assertRaises(MemoryError):
            wire.maps(large, 2 * pi)
