"""Differentiate Galerkin radiation patterns at the exact broadside direction."""

import unittest
import warnings
from math import pi

import torch

from antsolve import Galerkin
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.solvers import fields


def _dipole(length):
    a, b = Point(0, -0.01, 0), Point(0, 0.01, 0)
    return {
        "left": wire(Point(0, -length / 2, 0), a, radius=0.001),
        "right": wire(b, Point(0, length / 2, 0), radius=0.001),
    }, Voltage(a, b)


class ProjectionDerivatives(unittest.TestCase):
    def test_broadside_gain_curvature(self):
        mesh = mesh_for(*_dipole(0.5), counts={"left": (5,), "right": (5,)})

        def gain(x):
            length, azimuth, mhz = x.unbind()
            s = Galerkin().solve(*_dipole(length), frequency_hz=mhz * 1e6, mesh=mesh)
            return s.gain(azimuth_deg=azimuth, elevation_deg=0)

        x = torch.tensor([0.5, 0.0, 299.8], dtype=torch.float64)
        reverse = torch.autograd.functional.hessian(gain, x)
        self.assertTrue(torch.isfinite(reverse).all())
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
            )
            forward_over_reverse = torch.func.hessian(gain)(x)
        torch.testing.assert_close(reverse, forward_over_reverse, rtol=1e-7, atol=1e-10)
        # Check length, angle and frequency independently with forward values only.
        # At 10 kHz the second difference in gain is only about 6e-10.
        # Use a 200 kHz offset to resolve the curvature above roundoff.
        h = x.new_tensor([1e-4, 1e-2, 0.2])
        center = gain(x)
        shifts = torch.stack([gain(x + d) + gain(x - d) - 2 * center for d in torch.diag(h)])
        torch.testing.assert_close(reverse.diagonal(), shifts / h.square(), rtol=1e-4, atol=1e-10)

    def test_sinc_forward_and_first_derivative_unchanged(self):
        x = torch.tensor([-1.0, -1e-12, 0.0, 1e-12, 0.25], dtype=torch.float64, requires_grad=True)
        actual, expected = fields._sinc(x), torch.sinc(x / pi)
        torch.testing.assert_close(actual, expected, rtol=0, atol=0)
        (slope,) = torch.autograd.grad(actual.sum(), x, create_graph=True)
        torch.testing.assert_close(slope, torch.autograd.grad(expected.sum(), x)[0], rtol=0, atol=0)
        (curvature,) = torch.autograd.grad(slope.sum(), x)
        self.assertAlmostEqual(curvature[2].item(), -1 / 3)
