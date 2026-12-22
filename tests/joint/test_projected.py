"""Cartesian moments and radius derivatives of projected jacket currents."""

from math import pi
from unittest import TestCase

import numpy as np
import torch

from antsolve.solvers.joint import TubePath, _jacket, _polarization, _projected, round, round_fields

A = 0.001
K = 2.0


def projected(tube, outer):
    trace = _polarization.trace(tube, outer, ends=True)
    return _projected.current(tube, K, outer, trace)


def bent(m, angle=pi / 2):
    direction = (np.cos(angle), np.sin(angle), 0)
    return (
        TubePath((0, 0, 0), (1, 0, 0), first=(0, 1, 2))
        .arc(12 * A, direction, 1)
        .line(15 * A, 2)
        .arc(10 * A, (0, 0, 1), 1)
        .tube(A, m=m)
    )


def moments(tube, outer):
    """Integrate position times charge on both cylinders and both rims."""
    n, p = tube.panels, 2 * tube.m + 1
    x, weights = np.polynomial.legendre.leggauss(16)
    center, _, e1, e2 = tube.frame(np.arange(n)[:, None], (1 + x) / 2)
    area = tube.length[:, None, None] * weights[None, :, None] / 2

    def side(radius):
        # Only the constant and first harmonic survive the angle integral.
        result = np.zeros((n, p + 1, 3))
        result[:, 0] = (area * center).sum(axis=1)
        result[:, -1] = (-x[None, :, None] * area * center).sum(axis=1)
        if tube.m:
            result[:, 1] = (area * e1).sum(axis=1) * radius / 2
            result[:, 2] = (area * e2).sum(axis=1) * radius / 2
        return result.reshape(-1, 3)

    caps = np.zeros((14, 3))
    caps[0] = tube.a * tube.origin[0]
    caps[7] = tube.a * tube.frame(-1, 1.0)[0]
    metal = side(tube.a)
    return metal.T, np.vstack((metal, side(outer), caps)).T


class ProjectedCurrent(TestCase):
    def test_uniform_radial_flux(self):
        # A uniform radial flux and a linear panel slope with the same
        # amplitude. Integrating min(r,s)/max(r,s) over the annulus gives
        # (b²-a²)/2 - a² log(b/a) for the complete two-radius integral.
        tube = TubePath((0, 0, 0), (0, 1, 0)).line(0.5, 4, grading=2).tube(A, m=2)
        cols = _polarization._indices(tube)
        _, size = _polarization.sizes(tube, ends=True)
        flux = torch.zeros(size, dtype=torch.float64)
        flux[cols[:, [0, 4 * tube.m + 1]]] = 1
        factor = K**2 * tube.length.sum() * (4 / 3) / (4 * pi)
        for ratio in (1.0001, 1.5, 6.0):
            b = torch.tensor(A * ratio, dtype=torch.float64, requires_grad=True)
            trace = _polarization.trace(tube, b, ends=True)
            result = flux @ _jacket._radial(tube, b, K, trace) @ flux
            expected = factor * ((b - A) * (b + A) / 2 - A**2 * torch.log1p((b - A) / A))
            torch.testing.assert_close(result, expected, rtol=1e-11, atol=0)
            derivative = torch.autograd.grad(result, b)[0]
            torch.testing.assert_close(
                derivative, factor * (b - A) * (b + A) / b, rtol=1e-13, atol=0
            )

    def test_charge_and_current_dipoles(self):
        straight = TubePath((0, 0, 0), (1, 0, 0)).line(0.03, 4, grading=2)
        arc = TubePath((0, 0, 0), (1, 0, 0)).arc(12 * A, (0, 1, 0), 1)
        for tube in (straight.tube(A, m=0), arc.tube(A, m=1), bent(3), bent(1, 0.001)):
            for ratio in (1.0001, 1.5, 7.0):
                with self.subTest(m=tube.m, panels=tube.panels, ratio=ratio):
                    b = torch.tensor(ratio * A, dtype=torch.float64)
                    trace = _polarization.trace(tube, b, ends=True)
                    lift = _projected.current(tube, K, b, trace)
                    inner, all_sheets = moments(tube, b.item())
                    exact = all_sheets @ trace.numpy()
                    # The bound charge is minus the distributional divergence.
                    actual = -inner @ round.maps(tube, K)[1] @ lift.numpy()
                    np.testing.assert_allclose(actual, exact, rtol=1e-12, atol=1e-18)
                    # Check the actual vector samples used for radiation.
                    flux = torch.from_numpy(np.random.default_rng(77).normal(size=lift.shape[1]))
                    coeff = (lift @ flux).to(torch.complex128)
                    samples = round_fields.radiation(tube, K, coeff)
                    moment = sum(v.sum(0) for _, v in samples).numpy() / K
                    np.testing.assert_allclose(moment, exact @ flux.numpy(), atol=1e-18, rtol=1e-12)

    def test_axial_first_moment(self):
        tube = TubePath((0, 0, 0), (0, 0, 1), first=(1, 0, 0)).line(0.03, 2).tube(A, m=2)
        b = torch.tensor(6 * A, dtype=torch.float64)
        lift = projected(tube, b)
        # A cosine axial flux hat at the only interior node. Integrate
        # x times its axial current directly over the annular cross section.
        first_node = 2 * (2 * tube.m + 1) * tube.panels
        current = lift[:, first_node + 1].to(torch.complex128)
        samples = round_fields.radiation(tube, K, current)
        actual = sum(xyz[:, 0] @ v[:, 2].real for xyz, v in samples)
        radius = 2 * (b**3 - A**3) / (3 * (b**2 - A**2))
        expected = K * A * radius * tube.length.sum() / 4
        torch.testing.assert_close(actual, expected, atol=0, rtol=2e-14)

    def test_omit_higher_multipoles(self):
        tube = bent(5)
        lift = projected(tube, torch.tensor(7 * A, dtype=torch.float64))
        # An extra radial profile at a rim has zero net axial flux.
        self.assertFalse(lift[:, -13:-7].any() or lift[:, -6:].any())
        # All modes above one stay in the full charge interaction only.
        p = 2 * tube.m + 1
        azimuthal = lift[: -tube.panels].reshape(-1, p, lift.shape[1])
        self.assertFalse(azimuthal[:, 3:].any())
        radial = lift[:, : 2 * p * tube.panels].reshape(tube.n, tube.panels, 2 * p)
        self.assertFalse(radial[:, :, 3:p].any() or radial[:, :, p + 2 :].any())

    def test_radius_derivatives(self):
        for m in (0, 1, 3):
            tube = bent(m)
            _, count = _polarization.sizes(tube, ends=True)
            flux = torch.from_numpy(np.random.default_rng(79).normal(size=count))

            def response(ratio):
                return projected(tube, ratio * A) @ flux

            d = torch.tensor(1.5, dtype=torch.float64)
            forward = torch.func.jacfwd(response)(d)
            reverse = torch.func.jacrev(response)(d)
            step = 1e-5
            centered = (response(d + step) - response(d - step)) / (2 * step)
            torch.testing.assert_close(forward, reverse, atol=1e-15, rtol=2e-13)
            torch.testing.assert_close(forward, centered, atol=1e-10, rtol=2e-9)
