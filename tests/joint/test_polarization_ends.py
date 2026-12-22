"""Charge and material energy when mean axial flux can cross a jacket rim."""

from math import pi
from unittest import TestCase

import numpy as np
import torch

from antsolve.solvers.joint import TubePath, _polarization


def line(n=1, m=0):
    return TubePath((0, 0, 0), (1, 0, 0)).line(0.06, n, grading=3).tube(0.002, m=m)


def elbow():
    return (
        TubePath((0, 0, 0), (1, 0, 0), first=(0, 1, 1))
        .arc(0.016, (0, 1, 0), 3)
        .line(0.013, 2)
        .tube(0.002, m=2)
    )


class EndFlux(TestCase):
    def test_charge_on_both_rims(self):
        for tube in (line(), line(4, 3), elbow()):
            d, old = _polarization.sizes(tube)
            self.assertEqual(_polarization.sizes(tube, ends=True), (d, old + 14))
            b = 5.875 * tube.a
            with torch.device("meta"):
                trace = _polarization.trace(tube, b, ends=True)
            self.assertEqual(trace.shape, (2 * d + 14, old + 14))
            torch.testing.assert_close(
                trace[: 2 * d, :old], _polarization.trace(tube), rtol=0, atol=0
            )
            # Only the constant shape has nonzero integral, both on the
            # side panels and in each annular charge block.
            measure = torch.zeros(len(trace), dtype=torch.float64)
            measure[: 2 * d : 2 * tube.m + 2] = torch.from_numpy(np.tile(tube.length, 2))
            measure[2 * d :: 7] = tube.a
            self.assertLess((measure @ trace).abs().max().item(), 1e-17)
            expected = torch.zeros_like(trace[:, old:])
            expected[d, 0] = tube.a / tube.length[0]
            expected[2 * d - 2 * tube.m - 2, 7] = -tube.a / tube.length[-1]
            block = torch.eye(7, dtype=torch.float64)
            block[1, 0] = -(b - tube.a) / (b + tube.a)
            expected[-14:] = torch.block_diag(-block, block)
            torch.testing.assert_close(trace[:, old:], expected, atol=1e-16, rtol=1e-15)
            self.assertFalse(trace[-14:, :old].any())

    def test_unchanged_block_and_constant_axial_energy(self):
        for tube in (line(), line(8, 1), elbow()):
            n, p = tube.panels, 2 * tube.m + 1
            for ratio in (1.0001, 1.5, 5.875):
                b = torch.tensor(ratio * tube.a, dtype=torch.float64)
                blocked = _polarization.material(tube, b)
                metric = _polarization.material(tube, b, ends=True)
                torch.testing.assert_close(metric[:-14, :-14], blocked, atol=1e-14, rtol=1e-12)
                scale = metric.diagonal().rsqrt()
                scaled = scale[:, None] * metric * scale
                self.assertGreater(torch.linalg.eigvalsh(scaled).min().item(), 0)
                # Constant axial polarization has no radial field. Its energy
                # is independent of curvature in a transported frame.
                flux = torch.zeros(len(metric), dtype=torch.float64)
                flux[2 * p * n : 2 * p * n + (n - 1) * p : p] = 1
                flux[-14::7] = 1
                exact = tube.length.sum() * tube.a**2 / (pi * (b - tube.a) * (b + tube.a))
                torch.testing.assert_close(flux @ metric @ flux, exact, rtol=2e-12, atol=0)

    def test_odd_flux_energy(self):
        # With opposite endpoint coefficients on a single straight panel,
        # the linear flux is odd and every eliminated bubble is even.
        # Integrate the radial and axial fields directly in physical radius.
        tube = line()
        a, b, length = tube.a, 5.875 * tube.a, tube.length[0]
        poles = np.array([0, 2, -3, 12, 64, -20])
        x, weights = np.polynomial.legendre.leggauss(128)
        t, weights = (1 + x[:, None]) / 2, weights / 2
        r = a + (b - a) * t
        left = 1 - np.minimum(poles, 0)
        h = left + poles * t
        profile = np.hstack(((r * r - a * a) / (b * b - a * a), t * (1 - t) / h**2))
        slope = np.hstack(
            (2 * r / (b * b - a * a), (left - (2 * left + poles) * t) / (h**3 * (b - a)))
        )
        volume = weights * (b - a) * length / (2 * pi * r[:, 0])
        radial = (profile.T * volume) @ profile * (2 * a / length) ** 2
        axial = (slope.T * volume) @ slope * (a * a / 3)
        metric = _polarization.material(tube, torch.tensor(b, dtype=torch.float64), ends=True)
        lift = np.vstack((-np.eye(7), np.eye(7)))
        odd = lift.T @ metric[-14:, -14:].numpy() @ lift
        np.testing.assert_allclose(odd, radial + axial, rtol=1e-10, atol=1e-15)

    def test_join_two_elements(self):
        # Join the seven fluxes through a cut. Only w₀ survives at an
        # internal node, so minimize over the other six shared values.
        tube = line(2)
        b = torch.tensor(1.5 * tube.a, dtype=torch.float64)
        joint = np.r_[4, 21:27]
        # Per element, two radial coefficients and one bubble precede
        # the left and right end fluxes.
        indices = (np.r_[0, 1, 5, 7:14, joint], np.r_[2, 3, 6, joint, 14:21])
        full = np.zeros((27, 27))
        for length, cols in zip(tube.length, indices, strict=True):
            part = TubePath((0, 0, 0), (1, 0, 0)).line(length, 1).tube(tube.a, m=0)
            full[np.ix_(cols, cols)] += _polarization.material(part, b, ends=True).numpy()
        coupling = full[21:, :21]
        reduced = full[:21, :21] - coupling.T @ np.linalg.solve(full[21:, 21:], coupling)
        actual = _polarization.material(tube, b, ends=True)
        np.testing.assert_allclose(actual.numpy(), reduced, rtol=2e-12, atol=1e-16)

    def test_radius_derivatives(self):
        tube = elbow()

        def forms(ratio):
            b = ratio * tube.a
            return (
                _polarization.trace(tube, b, ends=True),
                _polarization.material(tube, b, ends=True),
            )

        ratio = torch.tensor(2.5, dtype=torch.float64)
        trace, gram = forms(ratio)
        dt, dm = torch.func.jacfwd(forms)(ratio)
        expected = torch.zeros_like(trace)
        expected[-13, -14] = 2 / (1 + ratio) ** 2
        expected[-6, -7] = -expected[-13, -14]
        torch.testing.assert_close(dt, expected, rtol=2e-15, atol=0)
        step = 1e-5
        fd = (forms(ratio + step)[1] - forms(ratio - step)[1]) / (2 * step)
        scale = gram.diagonal().rsqrt()
        self.assertLess((scale[:, None] * (dm - fd) * scale).abs().max(), 1e-7)

        def response(r):
            t, m = forms(r)
            return torch.stack((t[-13, -14], m[-14, -14], m[-2, -3]))

        reverse = torch.func.jacrev(response)(ratio)
        torch.testing.assert_close(
            reverse, torch.stack((dt[-13, -14], dm[-14, -14], dm[-2, -3])), rtol=2e-12, atol=1e-15
        )

    def test_preflight(self):
        tube = elbow()
        b = torch.tensor(1.5 * tube.a, dtype=torch.float64)
        with self.assertRaisesRegex(ValueError, "outer radius"):
            _polarization.trace(tube, ends=True)
        width = _polarization.sizes(tube, ends=True)[1] + 6 * (tube.panels - 1)
        limit = width**2 * 8
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            _polarization.workspace(tube, b, 10, limit - 1, ends=True)
        self.assertGreater(
            _polarization.workspace(tube, b, 10, limit, ends=True),
            _polarization.workspace(tube, b, 10, limit),
        )
