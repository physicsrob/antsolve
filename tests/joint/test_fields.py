"""Independent values, reciprocity and motion for the surface field projectors."""

import unittest
from math import pi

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
