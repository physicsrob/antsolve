"""Differentiate a reciprocal solve with live geometry and complex material."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import gradients as g, mixed, round
from antsolve.solvers.joint.assembly import Reactions
from tests.joint.fixtures import tetrahedron, tile, two_blocks


def _off_diagonal(target, source, k, offset, *, dielectric, derivative, order):
    c = np.array([[0.1j * np.exp(-offset[0])]])
    return np.stack((-c, 0 * c, 0 * c)) if derivative else c


def _diagonal(surface, k, epsilon, *, derivative, order):
    return np.array([[2 * epsilon if derivative else epsilon**2]])


def _response(x):
    a, b, _, rhs = two_blocks(x[0])
    surface = tile()
    c = g.mutual(surface, surface, 2.0, x[:3])
    d = g.dielectric(surface, 2.0, torch.complex(x[3], -x[4]))
    matrix = torch.cat((torch.cat((a, c.T), 1), torch.cat((c, b + d), 1)))
    return 1 / torch.linalg.solve(matrix, rhs)[0]


class Gradients(unittest.TestCase):
    @patch.object(g.coupling, "mutual", _off_diagonal)
    @patch.object(g.solid, "matrix", _diagonal)
    def test_complex_load_through_two_way_solve(self):
        x = torch.tensor([0.3, 0.0, 0.0, 2.0, 0.2], dtype=torch.float64, requires_grad=True)

        def explicit(p):
            a, b, c, _ = two_blocks(p[0])
            return (a - c.square() / (b + torch.complex(p[3], -p[4]).square())).squeeze()

        def measure(p):
            return torch.view_as_real(_response(p))

        z = _response(x)
        torch.testing.assert_close(z, explicit(x))
        reference = torch.func.jacrev(lambda p: torch.view_as_real(explicit(p)))(x.detach())
        torch.testing.assert_close(torch.func.jacrev(measure)(x), reference)
        torch.testing.assert_close(torch.func.jacfwd(measure)(x), reference)
        seed = torch.tensor(-0.25 + 0.9j, dtype=torch.complex128)
        z.backward(seed)
        torch.testing.assert_close(x.grad, torch.view_as_real(seed) @ reference)

    @patch.object(g.coupling, "mutual", _off_diagonal)
    @patch.object(g.solid, "matrix", _diagonal)
    def test_second_derivatives_rejected(self):
        x = torch.ones(5, dtype=torch.float64, requires_grad=True)
        slope = torch.autograd.grad(_response(x).imag, x, create_graph=True)[0]
        with self.assertRaisesRegex(NotImplementedError, "first derivatives only"):
            torch.autograd.grad(slope.sum(), x)
        with self.assertRaisesRegex(NotImplementedError, "first derivatives only"):
            torch.func.hessian(lambda p: _response(p).imag)(x.detach())

    def test_static_wavenumber_and_input_types(self):
        a, b = tile(), tetrahedron()
        with self.assertRaisesRegex(TypeError, "wavenumber"):
            g.dielectric(b, torch.tensor(2.0), torch.tensor(2.0, dtype=torch.complex128))
        with self.assertRaisesRegex(TypeError, "shape"):
            g.mutual(b, a, 2.0, torch.zeros(2, dtype=torch.float64))
        with self.assertRaisesRegex(TypeError, "complex128"):
            g.dielectric(b, 2.0, torch.tensor(2.0, dtype=torch.complex64))

    def test_material_at_unity(self):
        # A disappearing interface still has a nonzero first variation.
        mesh = tetrahedron()
        air = torch.tensor(1 + 0j, dtype=torch.complex128)

        def operator(eps):
            return g.dielectric(mesh, 2.0, eps, order=8)

        _, slope = torch.func.jvp(operator, (air,), (torch.ones_like(air),))
        self.assertGreater(torch.linalg.norm(slope).item(), 1.0)
        delta = 1e-5
        centered = (operator(air + delta) - operator(air - delta)) / (2 * delta)
        torch.testing.assert_close(slope, centered, atol=2e-8, rtol=2e-7)

    def test_shift_and_loss_in_a_dielectric_return(self):
        # For a single test edge on a metal plate, eliminate the dielectric
        # currents. The resulting scalar is the solid's feedback impedance.
        sheet, body = tile(), tetrahedron()
        signs = torch.ones((2 * body.n, 1), dtype=torch.float64)
        signs[body.n :] = -1

        def measure(x):
            # Loss is positive in the design coordinates.
            epsilon = torch.complex(x[3], -x[4])
            d = g.dielectric(body, 2.0, epsilon, order=8)
            c = g.mutual(body, sheet, 2.0, x[:3], dielectric=True)
            z = -(c.T @ (signs * torch.linalg.solve(d, c)))[0, 0]
            return torch.view_as_real(z)

        # Use a strided translation from one column of a coordinate array.
        coordinates = [[0.1, 0], [0.2, 0], [1.5, 0], [2.0, 0], [0.2, 0]]
        x = torch.tensor(coordinates, dtype=torch.float64)[:, 0]
        slopes = torch.func.jacrev(measure)(x)
        torch.testing.assert_close(torch.func.jacfwd(measure)(x), slopes, rtol=2e-11, atol=1e-11)
        for h in (1e-4, 5e-5):
            axes = torch.eye(len(x), dtype=x.dtype)
            centered = torch.stack(
                [(measure(x + h * v) - measure(x - h * v)) / (2 * h) for v in axes], dim=1
            )
            torch.testing.assert_close(slopes, centered, rtol=3e-7, atol=1e-9)

    def test_partial_is_lazy_and_uses_the_forward_geometry(self):
        calls = []

        def displaced(target, *args, **kwargs):
            calls.append(kwargs["derivative"])
            return target.points[1, 0] * _off_diagonal(target, *args, **kwargs)

        offset = torch.tensor([0.1, -0.2, 1.5], dtype=torch.float64, requires_grad=True)
        target = tile()
        owner = target.points.view()
        target.points.flags.writeable = False
        with patch.object(g.coupling, "mutual", displaced):
            z = g.mutual(target, tile(), 2.0, offset)
            self.assertEqual(calls, [False])
            owner[1, 0] *= 2
            slope = torch.autograd.grad(z.imag.sum(), offset)[0]
            self.assertEqual(calls, [False, True])
        torch.testing.assert_close(slope[0], -z[0, 0].imag)
        torch.testing.assert_close(slope[1:], torch.zeros_like(slope[1:]))

    def test_fixed_and_live_shifts_assemble_the_same_blocks(self):
        # A tube after a sheet becomes the source of the mixed kernel.
        sheet = tile()
        tube = round.Path([0, 0, 0], [1, -1, 1]).line(0.3, 2).tube(0.018, m=1)
        bodies = (sheet, tube, tetrahedron())
        shifts = torch.tensor(
            [[0.0, 0, 0], [0.1, -0.2, 3.0], [0.1, 0.2, 1.5]],
            dtype=torch.float64,
            requires_grad=True,
        )
        fixed = Reactions(2.0, order=8, mutual_order=6)._lower(bodies, 2, shifts.detach())
        moving = Reactions(2.0, order=8, mutual_order=6)._lower(bodies, 2, shifts)
        self.assertEqual(fixed.keys(), {(1, 0), (2, 0), (2, 1)})
        for pair, block in fixed.items():
            torch.testing.assert_close(moving[pair].detach(), block)
        direct = mixed.mutual(sheet, tube, 2.0, -shifts[1].detach().numpy(), order=6)
        torch.testing.assert_close(fixed[1, 0], torch.from_numpy(direct).T)
        slope = torch.autograd.grad(moving[1, 0].real.sum(), shifts)[0]
        self.assertGreater(slope[1].abs().max().item(), 0)
        torch.testing.assert_close(slope[0], -slope[1])
        torch.testing.assert_close(slope[2], torch.zeros_like(slope[2]))

    @patch.object(g.coupling, "mutual", _off_diagonal)
    def test_reject_batched_assembly(self):
        sheet = tile()
        configs = torch.ones((2, 3), dtype=torch.float64)
        with self.assertRaisesRegex(NotImplementedError, "one surface"):
            torch.vmap(lambda p: g.mutual(sheet, sheet, 2.0, p))(configs)

    def test_material_direction_after_subdivision(self):
        # Compare derivatives of each independently assembled operator on
        # two discretizations of the same homogeneous block.
        eps = torch.tensor(2.0 - 0.2j, dtype=torch.complex128)
        step = torch.tensor(0.3 - 0.7j, dtype=torch.complex128)
        for n in (1, 2):
            block = g.solid.cube((0.1, 0.2, 0.3), 0.4, n)

            def operator(e):
                return g.dielectric(block, 2.0, e, order=8)

            _, predicted = torch.func.jvp(operator, (eps,), (step,))
            h = 2e-5
            centered = (operator(eps + h * step) - operator(eps - h * step)) / (2 * h)
            scale = torch.linalg.norm(predicted).item()
            self.assertGreater(scale, 0)
            self.assertLess(torch.linalg.norm(predicted - centered).item() / scale, 2e-8)
