"""Direct current and charge integrals for the free-space reduced wire kernel."""

import unittest

import numpy as np
import torch

from experiments.integration.study import LineControl
from antsolve.kernels import NEC2
from antsolve.solvers.problem import Sampling, Wires

K = NEC2.two_pi


def _junction(radii):
    # Two inclined legs run into the junction and one runs out. Each also
    # has an ordinary interior cut and a free end.
    points = ((-0.095, -0.018, 0.025), (0, 0, 0), (0.075, 0.048, 0.043), (0.002, -0.084, 0.079))
    wires = Wires(
        tuple(torch.tensor(points, dtype=torch.float64)),
        ((0, 1), (1, 2), (3, 1)),
        tuple(torch.tensor(radii, dtype=torch.float64)),
    )
    return LineControl().prepare(wires, Sampling.from_counts((2, 2, 2), 1), 299.8e6, retain=True)


def _samples(system, order):
    """Integrate each trial in wavelengths on eight uniform Gauss panels."""
    x, w = np.polynomial.legendre.leggauss(order)
    panels = 8
    x = ((x + 1 + 2 * np.arange(panels)[:, None]) / panels - 1).ravel()
    w = np.tile(w, panels) / panels
    half = system.geometry.length.numpy()[:, None] / 2
    # Reserve two extra evaluations for point charges at the ends.
    t = half * np.r_[x, -1, 1]
    weights = (half * np.r_[w, 0, 0])[..., None]
    a, b, c = system.trial.numpy().transpose(1, 0, 2)[:, :, None, :]
    sin = np.sin(K * t)[..., None]
    cos = np.cos(K * t)[..., None]
    value = a + b * sin + c * (cos - 1)
    current = weights * value
    derivative = weights * K * (b * cos - c * sin)

    # D I adds +I(start) and -I(end) as atoms. Combine coincident traces
    # by KCL before the Green function receives any radius information.
    traces = np.zeros_like(derivative)
    traces[:, -2] = value[:, -2]
    traces[:, -1] = -value[:, -1]
    np.testing.assert_allclose(traces[::2, -1] + traces[1::2, -2], 0, atol=1e-12)
    np.testing.assert_allclose(traces[1, -1] + traces[2, -2] + traces[5, -1], 0, atol=1e-12)
    charge = derivative.copy()
    charge[[0, 4], -2] = traces[[0, 4], -2]
    charge[3, -1] = traces[3, -1]
    np.testing.assert_allclose(charge.sum(axis=(0, 1)), 0, atol=1e-12)
    return t, current, charge, derivative, derivative + traces


def _weak(system, order):
    """Double quadrature of G itself, with no line integration or field routines."""
    t, current, charge, distributed, tagged = _samples(system, order)
    g = system.geometry
    tangent, radius = g.direction.numpy(), g.radius.numpy()
    xyz = g.center.numpy()[:, None, :] + tangent[:, None, :] * t[..., None]
    n = len(radius)
    weak, one_sided, no_tips, separate = np.zeros((4, n, n), dtype=complex)
    for i in range(n):
        for j in range(n):
            d2 = np.sum((xyz[i, :, None] - xyz[j, None, :]) ** 2, axis=-1)
            ri = np.sqrt(d2 + radius[i] ** 2)
            rj = np.sqrt(d2 + radius[j] ** 2)
            receiver = np.exp(-1j * K * ri) / ri
            green = (receiver + np.exp(-1j * K * rj) / rj) / 2
            alignment = K**2 * (tangent[i] @ tangent[j])
            for matrix, kernel, q in (
                (weak, green, charge),
                (one_sided, receiver, charge),
                (no_tips, green, distributed),
                (separate, green, tagged),
            ):
                matrix += alignment * (current[i].T @ kernel @ current[j]) - q[i].T @ kernel @ q[j]
    return (1j * NEC2.eta / (4 * np.pi * K)) * np.stack((weak, one_sided, no_tips, separate))


def _relative(actual, expected):
    return np.linalg.norm(actual - expected) / np.linalg.norm(expected)


class WireReaction(unittest.TestCase):
    def test_equal_radius_control(self):
        system = _junction((0.0025,) * 3)
        weak, one_sided, _, separate = _weak(system, 18)
        self.assertLess(_relative(one_sided, weak), 1e-12)
        self.assertLess(_relative(separate, weak), 1e-12)
        self.assertLess(_relative(system.matrix.numpy(), weak), 1e-7)

    def test_unequal_radii_at_three_way_junction(self):
        system = _junction((0.0025, 0.004, 0.0018))
        weak, one_sided, no_tips, separate = _weak(system, 24)
        self.assertLess(_relative(_weak(system, 18)[0], weak), 1e-9)
        self.assertLess(_relative(weak.T, weak), 1e-12)
        # All three mistakes must be visible on this fixture. Even a
        # reciprocal kernel gives the wrong result with radius-tagged atoms.
        self.assertGreater(_relative(one_sided, weak), 1e-4)
        self.assertGreater(_relative(no_tips, weak), 0.01)
        self.assertGreater(_relative(separate, weak), 0.01)
        self.assertLess(_relative(system.matrix.numpy(), weak), 1e-7)
