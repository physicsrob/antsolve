"""Independent integrals for the experimental scalar current on a thin tube."""

import unittest
from dataclasses import replace
from math import pi

import numpy as np
import torch

from experiments.galerkin.cylinder import blocks, solve
from antsolve.kernels import NEC2, Plan
from antsolve.model import Model, Wire

K = NEC2.two_pi
FACTOR = 1j * NEC2.eta / (4 * pi * K)


def _plan(*wires, drive=((1, 1, 1),)):
    # Coordinates are in metres with wavelength exactly one metre.
    return Plan(Model(wires, drive, NEC2.speed_mhz))


def _wire(tag, n, start, end, a=0.001, x=0.0):
    return Wire(tag, n, (x, 0.0, start), (x, 0.0, end), a)


def _self(h, a, kernel):
    """Integrate axially first. Closed static moments and an independent smooth remainder."""
    x, w = np.polynomial.legendre.leggauss(96)
    t, w = (x + 1) / 2, w / 2
    if kernel == "tube":
        b, v = 2 * a * np.sin(pi * t / 2), w
    else:
        b, v = np.array([a]), np.array([1.0])
    # <log b> = log a for either kernel. I0, I1, I3 integrate z**m / R from 0 to h.
    r = np.hypot(h, b)
    i0 = v @ np.log((h + r) / a)
    i1 = v @ (r - b)
    i3 = v @ ((h**2 * r - 2 * b**2 * (r - b)) / 3)
    z = h * t**3
    r = np.hypot(z[:, None], b)
    regular = (np.expm1(-1j * K * r) / r @ v) * (3 * h * t**2 * w)
    i0 += regular.sum()
    i1 += regular @ z
    i3 += regular @ (z**3)
    constant = 2 * (h * i0 - i1)
    same = (2 * h / 3) * i0 - i1 + i3 / (3 * h**2)
    diag = K**2 * same - constant / h**2
    cross = K**2 * (constant / 2 - same) + constant / h**2
    return FACTOR * np.array([[diag, cross], [cross, diag]])


def _mutual(first, second):
    """Raw independent source and test azimuths, raw independent axial coordinates."""
    x, w = np.polynomial.legendre.leggauss(20)
    t, w = (x + 1) / 2, w / 2
    angle = (2 * pi / 40) * np.arange(40)
    first_xy = first.a[0] + first.radius * np.exp(1j * angle)
    second_xy = second.a[0] + second.radius * np.exp(1j * angle)
    rho = np.abs(first_xy[:, None] - second_xy)
    h1, h2 = first.b[2] - first.a[2], second.b[2] - second.a[2]
    z = first.a[2] + t[:, None] * h1 - second.a[2] - t * h2
    r = np.hypot(z[..., None, None], rho)
    green = (np.exp(-1j * K * r) / r).mean((-1, -2))
    shape = np.stack((1 - t, t)) * w
    vector = K**2 * h1 * h2 * (shape @ green @ shape.T)
    scalar = np.array([[1, -1], [-1, 1]]) * (w @ green @ w)
    return FACTOR * (vector - scalar)


class KernelIntegrals(unittest.TestCase):
    def test_self_against_axial_antiderivatives(self):
        for kernel in ("tube", "reduced"):
            for h, a in ((0.02, 1e-6), (0.024, 0.001), (0.0002, 0.001)):
                with self.subTest(kernel=kernel, h=h, a=a):
                    g = _plan(_wire(1, 1, 0, h, a)).geometry()
                    result = blocks(g, kernel=kernel)[0, 0].numpy()
                    np.testing.assert_allclose(result, _self(h, a, kernel), rtol=2e-12, atol=2e-11)

    def test_distinct_parallel_axes_against_four_dimensional_quadrature(self):
        first = _wire(1, 1, -0.00225, 0.00225)
        second = _wire(2, 1, 0.0011, -0.0016, x=0.004)
        g = _plan(first, second).geometry()
        z = blocks(g)
        torch.testing.assert_close(z[0, 1], z[1, 0].T, rtol=0, atol=0)
        np.testing.assert_allclose(z[0, 1].numpy(), _mutual(first, second), rtol=2e-12)

    def test_derivative_at_aligned_parallel_edges(self):
        # A projected integration boundary sits exactly at axial separation zero.
        for offset in (0.0, 0.125):
            p = _plan(_wire(1, 1, 0, 0.125), _wire(2, 1, offset, offset + 0.125, x=0.01))
            direction = p.starts.new_tensor([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])

            def mutual(dx):
                g = p.geometry(starts=p.starts + dx * direction)
                return blocks(g)[0, 1, 0, 1].imag

            shift = p.starts.new_zeros((), requires_grad=True)
            (grad,) = torch.autograd.grad(mutual(shift), shift)
            step = 1e-6
            diff = (mutual(step) - mutual(-step)) / (2 * step)
            torch.testing.assert_close(grad, diff, atol=1e-6, rtol=1e-7)

    def test_same_linear_current_after_unequal_subdivision(self):
        # Prolong the two coarse shape functions to the endpoints of every child.
        h = 0.02
        cuts = (0.0, 0.005, 0.42, 0.71, 1.0)
        children = tuple(
            _wire(i, 1, h * s, h * t) for i, (s, t) in enumerate(zip(cuts, cuts[1:]), 1)
        )
        t = torch.tensor([cuts[:-1], cuts[1:]], dtype=torch.float64).T.reshape(-1)
        basis = torch.stack((1 - t, t), dim=1).to(torch.complex128)
        for kernel in ("tube", "reduced"):
            fine = blocks(_plan(*children).geometry(), kernel=kernel)
            coarse = blocks(_plan(_wire(1, 1, 0, h)).geometry(), kernel=kernel)[0, 0]
            flat = fine.permute(0, 2, 1, 3).reshape(len(t), -1)
            torch.testing.assert_close(basis.T @ flat @ basis, coarse, rtol=2e-12, atol=1e-10)


class RooftopSolve(unittest.TestCase):
    def test_unit_drive_orientation_and_tips(self):
        left = _wire(1, 3, -0.25, 0.05)
        right = _wire(2, 2, 0.05, 0.25)
        excitation = ((1, 2, 0.5), (1, 3, 0.5))
        p = _plan(left, right, drive=excitation)
        q = _plan(left, replace(right, a=right.b, b=right.a), drive=excitation)
        for kernel in ("tube", "reduced"):
            s = solve(p, p.geometry(), kernel=kernel)
            r = solve(q, q.geometry(), kernel=kernel)
            self.assertEqual(s.matrix.shape, (4, 4))
            self.assertEqual(s.endpoints[0, 0], 0)
            self.assertEqual(s.endpoints[-1, -1], 0)
            torch.testing.assert_close(s.endpoints[:-1, 1], s.endpoints[1:, 0])
            torch.testing.assert_close(s.feed_current, s.mean[1:3].mean())
            torch.testing.assert_close(s.rhs, s.rhs.new_tensor([0.25, 0.5, 0.25, 0]))
            torch.testing.assert_close(s.endpoints[:3], r.endpoints[:3], atol=1e-14, rtol=1e-12)
            torch.testing.assert_close(
                s.endpoints[3:], -r.endpoints[3:].flip((0, 1)), atol=1e-14, rtol=1e-12
            )

    def test_triangular_current_radiation_resistance(self):
        # Fourier transform of a rooftop current of unit peak on [-h, h].
        h, a = 0.19, 0.003
        p = _plan(_wire(1, 2, -h, h, a))
        solution = solve(p, p.geometry())
        u, w = np.polynomial.legendre.leggauss(40)
        axial = h * np.sinc(K * h * u / (2 * pi)) ** 2
        # Direct integration over the circumference provides the tube form factor.
        theta = np.arange(24) * (2 * pi / 24)
        sin_theta = np.sqrt(1 - u**2)
        tube = np.cos(K * a * sin_theta[:, None] * np.cos(theta)).mean(1)
        resistance = NEC2.eta * K**2 / (8 * pi) * (w @ ((sin_theta * axial * tube) ** 2))
        self.assertAlmostEqual(solution.matrix[0, 0].real.item(), resistance, delta=1e-10)

    def test_gradients_follow_radius_spacing_and_axial_scale(self):
        p = _plan(_wire(1, 5, -0.25, 0.25), _wire(2, 4, -0.23, 0.27, x=0.01), drive=((1, 3, 1),))

        def objective(x):
            scales = torch.stack((x[1], x[1], x[2]))
            g = p.geometry(starts=p.starts * scales, ends=p.ends * scales, radii=p.radius * x[0])
            z = 1 / solve(p, g).feed_current
            return z.real + 0.6 * z.imag

        x = torch.ones(3, dtype=torch.float64, requires_grad=True)
        (grad,) = torch.autograd.grad(objective(x), x)
        step = 1e-6
        with torch.no_grad():
            diff = torch.stack(
                [
                    (objective(x + step * d) - objective(x - step * d)) / (2 * step)
                    for d in torch.eye(3, dtype=x.dtype)
                ]
            )
        torch.testing.assert_close(grad, diff, atol=1e-6, rtol=1e-7)

    def test_limits(self):
        first = _wire(1, 3, -0.25, 0.25)
        for second, reason in (
            (_wire(2, 3, -0.2, 0.2), "overlap"),
            (_wire(2, 3, -0.2, 0.2, x=0.003), "four radii"),
            (_wire(2, 3, -0.2, 0.2, a=0.002, x=0.01), "uniform"),
            (Wire(2, 3, first.b, (0.25, 0, 0.25), 0.001), "parallel"),
        ):
            p = _plan(first, second)
            with self.assertRaisesRegex(ValueError, reason):
                solve(p, p.geometry())
        p = _plan(_wire(1, 1, 0.0, 0.1))
        with self.assertRaisesRegex(ValueError, "two segments"):
            solve(p, p.geometry())
