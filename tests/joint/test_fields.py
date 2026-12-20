"""Independent values, reciprocity and motion for the surface field projectors."""

import unittest
from math import pi

import numpy as np
import torch

from necneo.solvers.joint import fields
from necneo.solvers.joint.types import Currents, ETA
from .fixtures import tetrahedron, tile


def _electric():
    return torch.arange(1, 7, dtype=torch.float64) * (0.2 - 0.1j)


def _magnetic():
    return torch.roll(_electric(), 2) * (0.3 + 0.8j)


class Radiation(unittest.TestCase):
    def test_signed_edge_and_global_phase(self):
        k = 1.7
        s = torch.tensor([1.0, 0.0, 0.125], dtype=torch.float64)
        j = torch.tensor([2.0 + 3.0j], dtype=torch.complex128)
        n = torch.tensor([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]], dtype=torch.float64)
        # Integrated RWG on the diagonal of the unit square. At normal
        # incidence both triangles have constant phase in the aperture.
        shape = torch.tensor([-1.0, 1.0, 0.0], dtype=torch.float64) / 3
        ref = (-1j * k * ETA / (4 * pi)) * torch.exp(1j * k * (n @ s))[:, None] * shape * j
        actual = fields.far((Currents(tile(), s, j),), k, n)
        torch.testing.assert_close(actual, ref, rtol=2e-14, atol=1e-13)

    def test_receive_reaction(self):
        # A nonunit, elliptically polarized wave exposes conjugation errors.
        d = torch.tensor([2.0, -1.0, 2.0], dtype=torch.float64) / 3
        p = torch.tensor([2.0 + 1.0j, 4.0 + 0.0j, -1.0j], dtype=torch.complex128)
        k = 0.28
        cases = (
            Currents(tile(), torch.tensor([1.0, 0.0, -0.5], dtype=torch.float64), _electric()[:1]),
            Currents(tetrahedron(), torch.zeros(3, dtype=torch.float64), _electric(), _magnetic()),
        )
        tx = fields.far(cases, k, d[None])[0]
        torch.testing.assert_close((d * tx).sum(), 0.0 * tx[0], atol=1e-13, rtol=0)
        reaction = 0.0
        for c in cases:
            rhs = fields.incident(c.surface, k, c.shift, d, p, dielectric=c.m is not None)
            reaction += rhs[: len(c.j)] @ c.j
            if c.m is not None:
                reaction -= rhs[len(c.j) :] @ c.m
        torch.testing.assert_close(
            tx @ p, (-1j * k * ETA / (4 * pi)) * reaction, atol=1e-13, rtol=1e-13
        )

    def test_joint_derivatives(self):
        body = tetrahedron()
        s = torch.tensor([0.1, -0.3, 0.17], dtype=torch.float64, requires_grad=True)
        j, m = _electric().requires_grad_(), _magnetic().requires_grad_()
        angle = torch.tensor(0.3, dtype=torch.float64, requires_grad=True)

        def project(s, j, m, angle):
            zero = torch.zeros_like(angle)
            direction = torch.stack((angle.sin(), zero, angle.cos()))
            pol = (0.2 - 0.7j) * torch.stack((angle.cos(), zero, -angle.sin()))
            tx = fields.far((Currents(body, s, j, m),), 2.7, direction[None])
            rx = fields.incident(body, 2.7, s, direction, pol, dielectric=True)
            return tx, rx

        self.assertTrue(torch.autograd.gradcheck(project, (s, j, m, angle), fast_mode=True))

    def test_input_errors(self):
        c = Currents(tile(), torch.zeros(3, dtype=torch.float64), _electric()[:1])
        with self.assertRaisesRegex(ValueError, "transverse"):
            fields.incident(c.surface, 1, c.shift, [0, 0, 1], [0, 0, 1])
        with self.assertRaisesRegex(ValueError, "unit"):
            fields.far((c,), 1, [[0, 1, 1]])
        with self.assertRaisesRegex(ValueError, "finite"):
            fields.far((c,), 1, [[0, 1, float("nan")]])


def _direct(body, k, point):
    """Independent 20 × 20 integration of the full point-source dyad."""
    x, w = np.polynomial.legendre.leggauss(20)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    t = np.stack([1 - u, (1 - v) * u, v * u], axis=-1).reshape(-1, 3)
    weights = (np.outer(w, w) * u / 4).ravel()
    electric, magnetic = np.zeros((2, 3), dtype=complex)
    for triangle, labels in zip(body.surface.xyz, body.surface.mapping, strict=True):
        pts = t @ triangle
        r = point - body.shift.numpy() - pts
        distance = np.linalg.norm(r, axis=1, keepdims=True)
        n = r / distance
        g = weights[:, None] * np.exp(-1j * k * distance) / (4 * pi * distance)
        c = (1 + 1j * k * distance) / (k * distance) ** 2
        for a, label in enumerate(labels):
            if label == 0:
                continue
            basis = (pts - triangle[a]) * np.sign(label)
            axial = (n * basis).sum(axis=1, keepdims=True)
            l = -1j * k * (g * ((1 - c) * basis + (3 * c - 1) * axial * n)).sum(axis=0)
            curl = -(g * (1j * k + 1 / distance) * np.cross(n, basis)).sum(axis=0)
            idx = abs(label) - 1
            j = body.j[idx].item()
            m = body.m[idx].item() if body.m is not None else 0
            electric += ETA * (j * l - m * curl)
            magnetic += j * curl + m * l
    return electric, magnetic


class Exterior(unittest.TestCase):
    def test_direct_electric_and_magnetic_dyads(self):
        shift = torch.tensor([0.1, -0.2, 0.3], dtype=torch.float64)
        bodies = (
            Currents(tetrahedron(), shift, _electric(), _magnetic()),
            Currents(tile(), -shift, _electric()[:1]),
        )
        k = 2.7
        p = np.array([[1.8, 1.3, 1.4], [8.7, -3.2, 1.0]])
        e, h = fields.near(bodies, k, p)
        expected = sum(np.array([_direct(c, k, r) for r in p]) for c in bodies)
        np.testing.assert_allclose(e.numpy(), expected[:, 0], rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(h.numpy(), expected[:, 1], rtol=1e-8, atol=1e-12)

    def test_sheet_jump_near_quadrature_node(self):
        # The observation approaches an interior point from either side.
        # The leading jump is local even though both faces emit fields.
        c = Currents(tile(), torch.zeros(3, dtype=torch.float64), _electric()[:1])
        q = fields.smooth_rule(6)[0, :3]
        point = q @ c.surface.xyz[0]
        delta = np.array([0, 0, 1e-9])
        k = 0.2
        e, h = fields.near((c,), k, [point + delta, point - delta])
        n = np.array([0.0, 0.0, 1.0])
        value = c.j.item()
        current = (point - c.surface.xyz[0, 1]) * value
        measured = np.cross(n, (h[0] - h[1]).numpy())
        np.testing.assert_allclose(measured, current, rtol=1e-6, atol=1e-9)
        # Divergence on this unit-flux triangle is 1/area.
        np.testing.assert_allclose((e[0, 2] - e[1, 2]).item(), 2j * ETA * value / k, rtol=1e-6)

    def test_exterior_only(self):
        shift = torch.tensor([1.0, -0.5, 0.25], dtype=torch.float64)
        c = Currents(tetrahedron(), shift, _electric(), _magnetic())
        for p in ([0.2, 0.3, 0], [0.0, 0.0, 0.0], [0.0, 0.5, 0.5]):
            with self.assertRaisesRegex(ValueError, "surface"):
                fields.near((c,), 1.0, [shift.numpy() + p])
        with self.assertRaisesRegex(ValueError, "inside"):
            fields.near((c,), 1.0, [shift.numpy() + 0.2])
        with self.assertRaisesRegex(ValueError, "no_grad"):
            fields.near((c,), 1.0, shift.requires_grad_()[None])
        with torch.no_grad():
            fields.near((c,), 1.0, [shift.numpy() + 0.45])
