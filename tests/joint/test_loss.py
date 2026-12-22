"""Round-wire diffusion impedances and surface-current dissipation."""

from math import pi, sqrt
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import loss
from antsolve.solvers.joint.round import Path
from antsolve.solvers.joint.types import K_PER_HZ

CU = 58e6
A = 1e-3
FREQ = 7.1e6


def path():
    return Path((0, 0, 0), (0, 0, 1), (1, 0, 0))


def reference(f, m):
    """Independent downward continued fraction for I_n/I_(n+1)."""
    z = (1 + 1j) * A * sqrt(pi * f * (4e-7 * pi) * CU)
    ratios = np.ones(513, complex)
    for n in range(511, -1, -1):
        ratios[n] = 2 * (n + 1) / z + 1 / ratios[n + 1]
    return z / (A * CU) * ratios[: m + 1]


def integrate(tube, f, current):
    """Sample both tangential components and integrate the local impedance form."""
    n, m = tube.panels, tube.m
    p = 2 * m + 1
    k = f * K_PER_HZ
    impedance = reference(f, m)
    phi = np.arange(128) * (2 * pi / 128)
    basis = [np.ones_like(phi)]
    for order in range(1, m + 1):
        basis.extend([np.cos(order * phi), np.sin(order * phi)])
    basis = np.array(basis)
    at_joint = np.zeros((n + 1, p), complex)
    at_joint[1:-1] = current[: (n - 1) * p].reshape(-1, p)
    divergence = current[(n - 1) * p : -n].reshape(n, p)
    axial_prime = np.diff(at_joint, axis=0) / tube.length[:, None]
    hoop = np.zeros_like(divergence)
    hoop[:, 0] = divergence[:, 0]
    for order in range(1, m + 1):
        c, s = 2 * order - 1, 2 * order
        hoop[:, s] = tube.a * (k * divergence[:, c] - axial_prime[:, c]) / order
        hoop[:, c] = -tube.a * (k * divergence[:, s] - axial_prime[:, s]) / order
    h = 1 - tube.a * tube.curvature @ np.array([np.cos(phi), np.sin(phi)])
    d = 2 * pi * tube.a
    jphi = (hoop @ basis) / (d * h)
    total = 0j
    u, w = np.polynomial.legendre.leggauss(6)
    correction = np.r_[0, np.repeat(impedance[1:] - impedance[0], 2)]
    for t, weight in zip((u + 1) / 2, w / 2, strict=True):
        axial = (1 - t) * at_joint[:-1] + t * at_joint[1:]
        axial[:, 0] += 4 * t * (1 - t) * current[-n:]
        js = (axial @ basis) / d
        field = ((axial * correction) @ basis) / (d * h)
        density = impedance[0] * (np.abs(js) ** 2 + np.abs(jphi) ** 2) + js.conj() * field
        total += weight * d * tube.length @ (h * density).mean(axis=1)
    return total + (impedance[1] - impedance[0]) * (tube.length @ abs(hoop[:, 0]) ** 2) / d


class RoundLoss(unittest.TestCase):
    def test_diffusion_impedance(self):
        tube = path().line(0.3, 3).tube(A, m=9)
        for f in (1.75e6, FREQ, 26.4045e6, 1.8e9):
            with self.subTest(frequency=f):
                z = loss.impedances(tube, f * K_PER_HZ, CU)
                self.assertEqual(z.dtype, np.complex128)
                np.testing.assert_allclose(z, reference(f, tube.m), rtol=1e-12)

    def test_mean_current(self):
        # One amp peak at the interior ring, linear falloff to either tip.
        tube = path().line(0.3, 2).tube(A, m=0)
        z = loss.matrix(tube, FREQ * K_PER_HZ, CU)
        expected = reference(FREQ, 0)[0] * (0.3 / 3) / (2 * pi * A)
        np.testing.assert_allclose(z[0, 0], expected, rtol=1e-13)
        self.assertGreater(z[0, 0].real, 0)
        self.assertGreater(z[0, 0].imag, 0)

    def test_uniform_circulation(self):
        # For unit E_phi, the regular magnetic field in the air replacing
        # the conductor is -2/(j omega mu a). Subtract this interior term.
        tube = path().line(1, 1).tube(A, m=1)
        z = loss.matrix(tube, FREQ * K_PER_HZ, CU)
        jwmu = 1j * 2 * pi * FREQ * 4e-7 * pi
        current = (A * CU * reference(FREQ, 0)[0] - 2) / (jwmu * A)
        np.testing.assert_allclose(z[0, 0], 1 / (2 * pi * A * current), rtol=1e-13)

    def test_bent_current_against_integrated_power(self):
        # Both components of the bend curvature are nonzero in this frame.
        tube = path().line(0.08, 3).arc(0.0025, (1, -2, 0), 3).line(0.025, 2).tube(A, m=4)
        z = loss.matrix(tube, FREQ * K_PER_HZ, CU)
        self.assertEqual(z.shape, (tube.n, tube.n))
        np.testing.assert_array_equal(z, z.T)
        np.linalg.cholesky(z.real)
        rng = np.random.default_rng(801)
        for _ in range(3):
            i = rng.normal(size=tube.n) + 1j * rng.normal(size=tube.n)
            np.testing.assert_allclose(i.conj() @ z @ i, integrate(tube, FREQ, i), rtol=2e-13)

    def test_unresolved_regimes(self):
        tube = path().line(0.3, 3).tube(A)
        k = FREQ * K_PER_HZ
        with self.assertRaises(TypeError):
            loss.matrix(None, k, CU)
        for sigma in (
            True,
            -1,
            0,
            2 + 1j,
            np.inf,
            np.nan,
            [CU],
            torch.tensor(CU, requires_grad=True),
        ):
            with self.subTest(sigma=sigma), self.assertRaises(ValueError):
                loss.matrix(tube, k, sigma)
        with self.assertRaisesRegex(ValueError, "displacement"):
            loss.matrix(tube, k, 0.001)
        with self.assertRaisesRegex(ValueError, "skin depths"):
            loss.matrix(tube, k / 10, CU)
        with self.assertRaisesRegex(ValueError, "wavenumber"):
            loss.matrix(tube, 300.0, CU)
        bend = path().arc(0.0012, (0, 1, 0), 3).tube(A)
        with self.assertRaisesRegex(ValueError, "inside bend"):
            loss.matrix(bend, k, CU)
