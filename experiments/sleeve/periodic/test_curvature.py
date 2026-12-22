"""Analytical checks for the research approximation, independent of the holdout."""

from math import log, pi
from unittest import TestCase

import numpy as np
import torch
from scipy.special import j0, j1, y0, y1

from .curvature import _feedback, _wall, terms

A, B = 0.0003175, 0.0018542
K, EPS = 31.0, 2.3 - 0.01j
VOLTAGE = 0.39 - 0.008j
HARMONICS = torch.tensor([-0.34 + 0.002j, 0.023 - 0.0004j], dtype=torch.complex128)


class MagneticProfile(TestCase):
    def test_straight_static_limit(self):
        d = B / A
        flat, bend, projected = terms(A, B, 0, 0, EPS, VOLTAGE, [0, 0], steps=128)
        variance = (0.25 - (d * log(d) / (d**2 - 1)) ** 2) / (4 * pi**2)
        mean = VOLTAGE - (log(d) / (1 - d**-2) - 0.5) / (2 * pi)
        np.testing.assert_allclose(projected, [mean**2, abs(mean) ** 2], rtol=1e-13)
        np.testing.assert_allclose(flat, variance, rtol=1e-8)
        np.testing.assert_array_equal(bend, 0)

    def test_straight_wave(self):
        # Independent cylindrical field with the same initial derivative.
        z = K * A
        slope = -1 / (2 * pi) - VOLTAGE * z**2 / 2
        lhs = [[j0(z), y0(z)], [-z * j1(z), -z * y1(z)]]
        p, q = np.linalg.solve(lhs, [VOLTAGE, slope])
        x, w = np.polynomial.legendre.leggauss(40)
        r = A + (B - A) * (1 + x) / 2
        field = p * j0(K * r) + q * y0(K * r)
        measure = w * r / (B + A)
        b = torch.tensor(B, dtype=torch.float64)
        actual = _wall(A, b, 0.0, VOLTAGE, 0 * HARMONICS, K, 128)
        np.testing.assert_allclose(
            actual, [measure @ field**2, measure @ abs(field) ** 2], rtol=1e-8
        )

    def test_logarithmic_self_reaction(self):
        # Integrate both triangles of the double area integral directly.
        x, w = np.polynomial.legendre.leggauss(32)
        r = A + (B - A) * (1 + x[:, None]) / 2
        s = A + (r - A) * (1 + x) / 2
        weights = (r * w[:, None] / (B + A)) * (s * (r - A) * w / (B**2 - A**2))
        kernel = -np.log(r / A) / (2 * pi)
        u = VOLTAGE + kernel
        v = VOLTAGE - np.log(s / A) / (2 * pi)
        reaction = 2 * np.sum(weights * kernel * u * v)
        energy = 2 * np.sum(weights * kernel * (u.conj() * v).real)
        scale = K**2 * pi * (B**2 - A**2)
        chi = torch.tensor(EPS - 1, dtype=torch.complex128)
        b = torch.tensor(B, dtype=torch.float64)
        expected = scale * np.array([(EPS - 1) * reaction, 2 * (EPS.real - 1) * energy])
        actual = _feedback(A, b, K, chi, torch.tensor(VOLTAGE, dtype=chi.dtype))
        np.testing.assert_allclose(actual, expected, rtol=1e-12)

    def test_frame_reversal(self):
        left = terms(A, B, 0.5 / B, K, EPS, VOLTAGE, HARMONICS)
        flipped = HARMONICS * torch.tensor([-1.0, 1.0])
        right = terms(A, B, -0.5 / B, K, EPS, VOLTAGE, flipped)
        torch.testing.assert_close(left, right, rtol=1e-11, atol=1e-13)

    def test_gradient(self):
        def evaluate(x):
            radius, angle, real, loss, excitation = x.unbind()
            eps = real - 1j * loss
            flat, bend, projected = terms(
                A, B * radius, angle / B, K, eps, VOLTAGE, excitation * HARMONICS, steps=12
            )
            z, power = flat + bend
            return torch.stack((z.real, z.imag, power.real, bend[0].real, projected[0].imag))

        x = torch.tensor([1, 0.5, 2.3, 0.01, 1], dtype=torch.float64, requires_grad=True)
        d = torch.tensor([0.4, -0.3, 0.5, 0.08, 0.4], dtype=x.dtype)
        _, slope = torch.func.jvp(evaluate, (x,), (d,))
        reverse = torch.func.jacrev(evaluate)(x) @ d
        h = 1e-5
        centered = (evaluate(x + h * d) - evaluate(x - h * d)) / (2 * h)
        torch.testing.assert_close(slope, reverse, rtol=1e-9, atol=1e-12)
        torch.testing.assert_close(slope, centered, rtol=1e-7, atol=1e-10)
