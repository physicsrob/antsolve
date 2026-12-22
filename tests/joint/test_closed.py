"""Periodic round conductors, from ring continuity to measured port currents."""

from dataclasses import replace
from unittest import TestCase

import numpy as np
import torch

from necneo.solvers.joint import Port, TubePath, curved, ring_current, round as wire
from necneo.solvers.joint.types import Currents

X, Y, Z = np.eye(3)
R, A = 0.006, 0.0009


def square(*, cut=0, refine=1):
    # Start at a line or arc boundary, keeping the physical feed fixed.
    spans = [
        (0.004, X, True),
        (0.018, X, False),
        (R, Y, False),
        (0.04, Y, False),
        (R, -X, False),
        (0.04, -X, False),
        (R, -Y, False),
        (0.04, -Y, False),
        (R, X, False),
        (0.018, X, False),
    ]
    origin, t = -0.002 * X, X
    for length, out, _ in spans[:cut]:
        origin = origin + length * (t if np.array_equal(t, out) else t + out)
        t = out
    path = TubePath(origin, t, Z)
    for length, out, drive in spans[cut:] + spans[:cut]:
        if np.array_equal(t, out):
            path.line(length, refine * (2 if length == 0.04 else 1), drive=drive)
        else:
            path.arc(length, out, refine)
        t = out
    return path


class ClosedRound(TestCase):
    def test_periodic_geometry(self):
        path = square()
        with self.assertRaisesRegex(ValueError, "clearance"):
            path.tube(A)
        port = path.port(A, closed=True)
        t = port.surface
        self.assertTrue(t.closed)
        self.assertEqual(t.rings, t.panels)
        self.assertEqual(t.n, 11 * t.panels)
        np.testing.assert_array_equal(t.joint[[0, -1]], [[t.panels, 1], [t.panels - 1, t.panels]])
        np.testing.assert_allclose(t.frame(-1, 1), t.frame(0, 0), atol=3e-16)
        self.assertAlmostEqual(t.length @ port.drive, 1)
        with self.assertRaisesRegex(ValueError, "boolean"):
            path.tube(A, closed=1)
        bad = t.joint.copy()
        bad[-1, 1] = -1
        with self.assertRaisesRegex(ValueError, "connectivity"):
            wire.snapshot(replace(t, joint=bad))
        with self.assertRaisesRegex(ValueError, "close"):
            path.line(0.001, 1).tube(A, closed=True)

    def test_seam_continuity_and_drive(self):
        rng = np.random.default_rng(7782)
        for m in (0, 1, 3):
            port = square().port(A, m=m, closed=True)
            t = port.surface
            p, k = 2 * m + 1, 4.7
            v, d = wire.maps(t, k)
            j = rng.normal(size=t.n) + 1j * rng.normal(size=t.n)
            field = (v @ j).reshape(t.panels, 3 * p + 1)
            left, right, hoop = np.split(field[:, :-1], 3, axis=1)
            charge = (d @ j).reshape(t.panels, p + 1)
            np.testing.assert_array_equal(left, np.roll(right, 1, axis=0))
            np.testing.assert_allclose(t.length @ d[:: p + 1], 0, atol=2e-15)
            derivative = (right - left) / t.length[:, None]
            order = np.arange(1, m + 1) / A
            derivative[:, 1::2] += order * hoop[:, 2::2]
            derivative[:, 2::2] -= order * hoop[:, 1::2]
            np.testing.assert_allclose(derivative, k * charge[:, :p], atol=5e-12)
            body = Currents(t, torch.zeros(3), torch.tensor(j, requires_grad=True))
            np.testing.assert_array_equal(ring_current(body, 0, 0).item(), right[-1, 0])
            u = (1 + np.array([-1, 1]) / np.sqrt(3)) / 2
            sample = ring_current(body, np.arange(t.panels)[:, None], u).mean(dim=1)
            for source in (port, Port(t, np.ones(t.panels) / t.length.sum())):
                total = (sample * torch.tensor(source.drive * t.length)).sum()
                test = torch.tensor(wire.drive(source), dtype=body.j.dtype)
                torch.testing.assert_close(total, test @ body.j)
                (gradient,) = torch.autograd.grad(total.real, body.j, retain_graph=True)
                torch.testing.assert_close(gradient, test)

    def test_move_seam_from_line_to_bend(self):
        a, b = [square(cut=cut).port(A, m=1, closed=True) for cut in (0, 2)]
        n = a.surface.panels
        # Ring i is the outgoing ring of panel i. Rotate the three blocks
        # of rings, panel harmonics and quadratic corrections together.
        index = np.roll(np.arange(n), -2)
        modes = np.arange(3 * n).reshape(n, 3)[index].ravel()
        permute = np.r_[modes, 3 * n + modes, 6 * n + index]
        np.testing.assert_array_equal(wire.drive(b), wire.drive(a)[permute])
        original = curved.matrix(a.surface, 40.0, order=6)
        moved = curved.matrix(b.surface, 40.0, order=6)
        np.testing.assert_allclose(original, original.T, rtol=0, atol=2e-12)
        np.testing.assert_allclose(moved, original[np.ix_(permute, permute)], rtol=1e-10, atol=1e-9)
