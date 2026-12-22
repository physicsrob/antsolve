"""GN 0 radial screen checks with the pinned tilted-wire terrain example."""

import unittest
from dataclasses import replace

import numpy as np
import torch

import antsolve
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import Galerkin
from antsolve.kernels import NEC2, Plan
from tests.test_solver_ground import MONOPOLE, _decks, _prepare, wire_matrix
from tests.test_solver_ground_reflection import ANGLES, _Quadrature
from tests.test_terrain import DRIVE, SCREEN, SOIL, deck, rp


class _Screen(_Quadrature):
    def __init__(self, system):
        super().__init__(system.geometry, system.plan.soil, system.trial, 20)
        self.screen = system.plan.m.screen

    def factors(self, cosine, displacement=None):
        # RP 0 uses the homogeneous plane even with an active screen.
        if displacement is None:
            return super().factors(cosine)
        # Find the reflection point in metres and combine the radial
        # impedance in parallel with the plane. Solve for TM and TE.
        c = self.centers if displacement.ndim == 3 else self.centers[:, None]
        xy = c[..., :2] + displacement[..., :2] * (c[..., 2:] / displacement[..., 2:])
        radius = np.linalg.norm(xy, axis=-1) * self.wave
        width = self.screen.count * self.screen.radius
        rho = np.hypot(radius, width)
        wire = 1j * NEC2.screen_scale / self.screen.count * rho * np.log(rho / width)
        soil = np.sqrt(self.eps)
        u = np.where(rho <= self.screen.length, wire / (NEC2.eta + soil * wire), 1 / soil)
        root = np.sqrt(1 - u**2 * (1 - cosine**2))
        return (cosine - u * root) / (cosine + u * root), (root - u * cosine) / (root + u * cosine)


class ScreenTests(unittest.TestCase):
    def test_shared_collocation_retains_historical_screen(self):
        data = deck(
            SCREEN,
            DRIVE,
            "NE 0 2 1 2 -.05 .1 .15 .45 0 .27",
            "NH 0 2 1 2 -.05 .1 .15 .45 0 .27",
            rp(0),
        )
        reference = antsolve.compat.simulate(data)
        actual = _SharedNEC2().simulate(data)
        self.assertEqual(_untimed(reference.listing), _untimed(actual.listing))
        self.assertEqual(
            reference.results[0].execution.model.screen, antsolve.RadialScreen(32, 0.3, 0.001)
        )

    def test_tilted_wire_and_screen_both_polarizations(self):
        body = deck(SCREEN, DRIVE, rp(0))
        system, response = _prepare(body)
        ref = _Screen(system)
        plan = Plan(replace(system.plan.m, ground=-1, ge=0, screen=None))
        free, _ = wire_matrix(plan, system.geometry, system.trial)
        drive = system.cells.voltage_on_segment(4, 1)
        section, weights = next(system.cells.weights((drive,)))
        mean = weights @ ref.mean[section]
        image = ref.image_matrix()
        coeff = np.linalg.solve(free.numpy() + (image + image.T) / 2, mean.conj())
        np.testing.assert_allclose(response.port_currents_a[0], mean @ coeff, rtol=1e-8)
        sites = np.array(
            [[-0.05, 0.1, 0.15], [0.4, 0.1, 0.15], [-0.05, 0.1, 0.42], [0.4, 0.1, 0.42]]
        )
        for kind, expected in zip(("E", "H"), ref.near(coeff, sites), strict=True):
            actual = response.near_field(sites, kind)
            np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-10)
        far = np.column_stack(response.far_field(*torch.from_numpy(ANGLES)))
        np.testing.assert_allclose(far, ref.far(coeff), rtol=1e-8, atol=1e-11)
        homogeneous = Galerkin().simulate(body.replace(SCREEN, SOIL)).results[0]
        self.assertGreater(
            abs(homogeneous.impedances[0] - 1 / response.port_currents_a[0].item()), 1
        )

    def test_centered_vertical_wire_has_zero_radial_wire_impedance(self):
        # Every specular point is on the axis. The screen reflection is
        # perfect for these wire interactions, even though RP 0 differs.
        pec, _ = _decks(MONOPOLE)
        run = Galerkin().simulate(pec.replace("GN 1", SCREEN))
        reference = Galerkin().simulate(pec)
        np.testing.assert_allclose(
            run.results[0].solution.currents,
            reference.results[0].solution.currents,
            rtol=1e-10,
            atol=1e-13,
        )
        self.assertGreater(
            np.max(
                abs(
                    run.results[-1].observations[0].values
                    - reference.results[-1].observations[0].values
                )
            ),
            1e-3,
        )
