"""Terrain rows must consume the solved currents and their physical units."""

import unittest
from math import pi

import numpy as np
import torch

import antsolve
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import Galerkin
from antsolve.kernels import NEC2
from tests.test_ground_wave import DIPOLE, SCAN
from tests.test_solver_ground import _prepare
from tests.test_terrain import DRIVE, SCREEN, SOIL, STEP, deck, rp


class Terrain(unittest.TestCase):
    def test_all_seven_rp_modes_on_the_same_solution(self):
        data = deck(SCREEN, STEP, DRIVE, rp(0), SCAN.strip(), *(rp(k) for k in range(2, 7)))
        reference = antsolve.compat.simulate(data)
        self.assertEqual(
            _untimed(_SharedNEC2().simulate(data).listing), _untimed(reference.listing)
        )
        for cuts in (1, 2):
            run = Galerkin().simulate(data, subdivisions=cuts)
            system, response = _prepare(data, parts=cuts)
            self.assertEqual([r.observations[0].grid.mode for r in run.results], list(range(7)))
            for result, target in zip(run.results, reference.results, strict=True):
                self.assertIs(result.solution, run.results[0].solution)
                obs, original = result.observations[0], target.observations[0]
                np.testing.assert_array_equal(obs.points, original.points)
                self.assertTrue(np.isfinite(obs.values).all())
                if obs.grid.mode == 1:
                    self.assertIsNone(obs.pattern)
                    self.assertGreater(abs(obs.values[:, 2]).max(), 1e-7)
                    continue
                # Cross-check the separate NEC FFLD projection on the actual
                # Galerkin coefficients. Its historic scale multiplies pi*d.
                theta, phi = torch.from_numpy(obs.points.T * NEC2.radians_per_degree)
                fields = system.plan.field(
                    system.geometry,
                    response._abc,
                    theta,
                    phi,
                    mode=obs.grid.mode,
                    cliff=obs.grid.cliff,
                )
                scale = NEC2.eta * NEC2.two_pi / (4 * pi) / (2 * NEC2.pi * NEC2.radiation_scale)
                np.testing.assert_allclose(
                    obs.values, scale * np.column_stack(fields), rtol=1e-8, atol=1e-12
                )
            values = [r.observations[0].values for r in run.results]
            for i, j in ((0, 4), (2, 3), (4, 5), (5, 6)):
                self.assertGreater(np.linalg.norm(values[i] - values[j]), 1e-5)
            self.assertIn("SECOND MEDIUM", run.listing)

    def test_cliff_with_zero_height_and_identical_soil_is_invisible(self):
        step = "GD 0 0 0 0 13 .005 .26 0"
        for ground, modes in [(SOIL, (0, 2, 3)), (SCREEN, (4, 5, 6))]:
            a, b, c = (
                Galerkin().simulate(deck(ground, step, DRIVE, *(rp(k) for k in modes))).results
            )
            for other in (b, c):
                np.testing.assert_allclose(
                    a.observations[0].values, other.observations[0].values, rtol=1e-11, atol=1e-13
                )

    def test_ground_wave_space_term_has_physical_range_phase_and_no_radial_field(self):
        for ground in ("GN 1", "GN -1", SOIL):
            # Use the space-wave branch of GFLD at more than 100000 lambda.
            data = DIPOLE.replace(SOIL, ground) + "RP 1 2 2 0 30000 17 2000 77 300000\nEN\n"
            obs = Galerkin().simulate(data, subdivisions=2).results[0].observations[0]
            system, response = _prepare(data, parts=2)
            rho, phi, z = obs.points.T
            r = np.hypot(rho, z)
            angles = torch.from_numpy(np.arctan2(rho, z)), torch.from_numpy(
                phi * NEC2.radians_per_degree
            )
            far = np.column_stack(response.far_field(*angles))
            phase = np.exp(-1j * NEC2.two_pi * r / system.geometry.wavelength.item())
            np.testing.assert_allclose(
                obs.values[:, :2], far * (phase / r)[:, None], rtol=5e-10, atol=1e-16
            )
            np.testing.assert_array_equal(obs.values[:, 2], 0)

    def test_norton_wave_keeps_all_complex_components_and_superposes(self):
        data = DIPOLE + SCAN + "EX 0 1 4 0 .5 -.75\n" + SCAN + "EN\n"
        for solver in (_SharedNEC2(), Galerkin()):
            first, second = solver.simulate(data).results
            a, b = first.observations[0], second.observations[0]
            self.assertTrue(np.all(np.abs(a.values).max(axis=0) > 1e-6))
            np.testing.assert_allclose(b.values, (0.5 - 0.75j) * a.values, rtol=2e-11, atol=1e-16)
            self.assertEqual(second.solution.factor_seconds, 0)
