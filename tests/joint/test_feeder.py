"""Orientation, moving cuts and identifiable wave fits on explicit conductors."""

from types import SimpleNamespace
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath, ring_current
from antsolve.solvers.joint.feeder import fit_current_waves, pair_current_rms, pair_currents
from antsolve.solvers.joint.types import Currents


class WaveFit(unittest.TestCase):
    def test_plane_and_derivative(self):
        x = np.array([-0.7, -0.56, -0.28, -0.1, -0.04])
        g = 0.05 + 7.4j
        a = 0.4 - 0.8j
        gamma = torch.tensor(0.25 + 0.3j, dtype=torch.complex128, requires_grad=True)
        i = a * (torch.from_numpy(np.exp(-g * x)) - gamma * torch.from_numpy(np.exp(g * x)))
        for plane in (-0.23, 0.0, 0.34):
            fit = fit_current_waves(x, i, beta=g.imag, plane_m=plane, attenuation=g.real)
            self.assertLess(fit.relative_residual, 1e-14)
            self.assertLess(fit.condition, 4)
            self.assertAlmostEqual(fit.incident.item(), a * np.exp(-g * plane))
            self.assertAlmostEqual(fit.reflection.item(), gamma.item() * np.exp(2 * g * plane))
        (derivative,) = torch.autograd.grad(fit.reflection.real, gamma)
        self.assertAlmostEqual(derivative.item(), np.exp(2 * g * plane).conjugate())

    def test_diagnostics(self):
        x = np.linspace(0, 2, 11)
        signal = np.exp(-1j * x) + 0.4j * np.exp(1j * x) + 0.11 * np.cos(5 * x)
        fit = fit_current_waves(x[::-1], signal[::-1], beta=1.0, plane_m=0.0)
        matrix = np.column_stack((np.exp(-1j * x), np.exp(1j * x)))
        (a, b), residual, _, _ = np.linalg.lstsq(matrix, signal, rcond=None)
        self.assertAlmostEqual(fit.reflection.item(), -b / a)
        self.assertAlmostEqual(
            fit.relative_residual.item(), np.sqrt(residual[0]) / np.linalg.norm(signal)
        )
        self.assertAlmostEqual(fit.condition, np.linalg.cond(matrix))

    def test_rescaling(self):
        x = np.arange(6.0)
        for scale in (1e-180, 1e180):
            i = scale * (np.exp(-1j * x) + 0.5 * np.exp(1j * x))
            fit = fit_current_waves(x, i, beta=1.0, plane_m=0.0)
            self.assertLess(fit.relative_residual, 1e-14)
            self.assertAlmostEqual(fit.reflection.item(), -0.5)

    def test_unresolved(self):
        x = np.arange(4.0)
        for sample, values, k in (
            (x, np.ones(2), 1),
            (x, [0] * 4, 1),
            (x, np.exp(1j * x), 1),
            (x, np.ones(4), np.pi),
            (x, np.ones(4), np.pi / 2),  # Both fitted amplitudes vanish.
            (x, np.ones(4), 1e-12),
            (x, np.ones(4), 0),
            (x, [1, 2, np.inf, 0], 1),
            (x[:2], [1, 2], 1),
        ):
            with self.subTest(k=k, values=values), self.assertRaises(ValueError):
                fit_current_waves(sample, values, beta=k, plane_m=0.0)
        with self.assertRaises(ValueError):
            fit_current_waves(x, np.ones(4), beta=2, plane_m=1e5, attenuation=1)


class Sampling(unittest.TestCase):
    def setUp(self):
        self.axis = np.array([1.0, 2.0, -2.0]) / 3
        a = TubePath((0, 0, 0), self.axis).line(1, 2).line(1, 3, grading=2)
        b = TubePath(2 * self.axis + [0, 1, 1], -self.axis).line(2, 2)
        self.move = torch.tensor(0.2, dtype=torch.float64, requires_grad=True)

        def body(path):
            t = path.tube(0.001, m=2)
            shift = self.move * torch.from_numpy(self.axis)
            j = torch.arange(t.n, dtype=torch.float64) * (1 - 0.3j)
            return Currents(t, shift, j, jacket_radius=0.0015)

        self.state = SimpleNamespace(currents=(body(a), body(b)))

    def test_orientation_and_shift(self):
        x = np.array([0.45, 1.7, 1.2, 0.2, 2.2])
        a, b = self.state.currents
        pair = pair_currents(self.state, (0, 1), (1, 0), x, direction=3 * self.axis)
        left = ring_current(a, [0, 4, 2, 0, 4], [0.5, 0.1, 0, 0, 1])
        right = -ring_current(b, [1, 0, 1, 1, 0], [0.75, 0.5, 0, 1, 0])
        torch.testing.assert_close(pair.first, left)
        torch.testing.assert_close(pair.second, right)
        torch.testing.assert_close(pair.common, (left + right) / 2)
        torch.testing.assert_close(pair.differential, (left - right) / 2)
        # Reverse both the chosen direction and order of the conductors.
        flip = pair_currents(self.state, (1, 0), (0, 0), -x, direction=-self.axis)
        torch.testing.assert_close(flip.common, -pair.common)
        torch.testing.assert_close(flip.differential, pair.differential)
        # A positive translation moves the first cut backwards along the
        # first leg and forwards on the reversed leg.
        (slope,) = torch.autograd.grad(pair.common[0].real, self.move)

        def common(dx):
            i = ring_current(a, 0, 0.5 - 2 * dx)
            j = ring_current(b, 1, 0.75 + dx)
            return ((i - j) / 2).real.item()

        self.assertAlmostEqual(slope.item(), (common(1e-5) - common(-1e-5)) / 2e-5)

    def test_rms_with_different_meshes(self):
        # A five-node closed Newton-Cotes rule is independently exact for
        # quartics. Supply the known physical seams of both tubes by hand.
        cuts = np.array([0.317, 0.7, 1.2, 1.2 + 1 / 9, 1.2 + 4 / 9, 2.013])
        lo, hi = cuts[0], cuts[-1]
        pos = np.linspace(cuts[:-1], cuts[1:], 5).T
        w = np.diff(cuts)[:, None] * np.array([7, 32, 12, 32, 7]) / (90 * (hi - lo))
        samples = pair_currents(self.state, (0, 0), (1, 0), pos.ravel(), direction=self.axis)
        rms = pair_current_rms(self.state, (0, 1), (1, 0), (lo, hi), direction=self.axis)
        for value, profile in (
            (rms.common, samples.common),
            (rms.differential, samples.differential),
        ):
            expected = (torch.from_numpy(w.ravel()) * profile.abs().square()).sum()
            torch.testing.assert_close(value.square(), expected, rtol=1e-13, atol=1e-13)
        # Move both conductors through a fixed window. The change in the
        # integrated square equals what enters at one end minus what leaves.
        (slope,) = torch.autograd.grad(rms.common.square(), self.move)
        entering, leaving = samples.common[[0, -1]].abs().square()
        torch.testing.assert_close(slope, (entering - leaving) / (hi - lo), rtol=1e-12, atol=1e-11)
        for invalid in ((hi, lo), (0.19, hi), (lo, 2.3)):
            with self.assertRaises(ValueError):
                pair_current_rms(self.state, (0, 0), (1, 0), invalid, direction=self.axis)

    def test_reject_mistakes(self):
        for selector, cut, axis in [
            ((0, 1), [0.45], self.axis),
            ((1, 1), [0.45], self.axis),
            ((-1, 0), [0.45], self.axis),
            ((1, 0), [0.45], (0, 0, 0)),
            ((1, 0), [0.45], (0, 0, 1)),
            ((1, 0), [0.45, 2.201], self.axis),
            ((1, 0), [0.199], self.axis),
            ((1, 0), [np.nan], self.axis),
        ]:
            with self.subTest(selector=selector, cut=cut), self.assertRaises(ValueError):
                pair_currents(self.state, (0, 0), selector, cut, direction=axis)


class Solved(unittest.TestCase):
    def test_equal_and_unequal_tube_lengths(self):
        places = np.linspace(0.015, 0.18, 17)

        def solve(offset):
            path = TubePath((-0.025, 0, 0.21 - offset), (0, 0, -1))
            path.line(0.20 - offset, 8).arc(0.01, (1, 0, 0), 2)
            path.line(0.03, 2, drive=True).arc(0.01, (0, 0, 1), 2).line(0.20 + offset, 8)
            port = path.port(0.0005, m=0)
            state = DefaultSolver().solve_surfaces(port, frequency_hz=310e6, order=6)
            with self.assertRaisesRegex(ValueError, "straight"):
                pair_currents(state, (0, 1), (0, 4), places, direction=(0, 0, 1))
            return pair_currents(state, (0, 4), (0, 0), places, direction=(0, 0, 1))

        symmetric = solve(0.0)
        self.assertLess(symmetric.common.norm(), symmetric.differential.norm() * 1e-9)
        shifted, mirrored = solve(0.02), solve(-0.02)
        self.assertGreater(shifted.common.norm(), shifted.differential.norm() * 0.01)
        torch.testing.assert_close(shifted.common, -mirrored.common)
        torch.testing.assert_close(shifted.differential, mirrored.differential)
