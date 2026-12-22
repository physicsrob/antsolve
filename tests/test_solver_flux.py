"""A local conservation test including the holes made by physical wires."""

from dataclasses import replace
from math import pi
import unittest
from unittest.mock import patch

import numpy as np
import torch

from experiments.design.antennas import dipole
from experiments.galerkin import flux, meshes
from antsolve import NEC2
from antsolve.design import PerfectGround, Point, Voltage, solve, wire
from antsolve.design import _flux
from antsolve.design.diagnostics import box_flux
from antsolve.kernels import Plan, exterior
from tests.test_solver_design import _doublet


class ExteriorPower(unittest.TestCase):
    def test_charge_projection_matches_independent_dyad(self):
        model = meshes.feeder(1, spacing=0.05).model
        plan = Plan(model)
        g = plan.geometry()
        # Deliberately discontinuous currents. Both endpoint charges matter.
        generator = torch.Generator().manual_seed(913)
        abc = tuple(
            torch.randn(plan.n, dtype=torch.complex128, generator=generator) for i in range(3)
        )
        points = np.array(
            [[0.0011, -0.025, 14.5], [0.3, 0.2, 15.1], [0.01, 0.0, 0.9], [3.0, -2.0, -4.0]]
        )
        expected = flux.project(g, [abc], points, 18)
        for value, control in zip(exterior.fields(g, abc, points), expected, strict=True):
            np.testing.assert_allclose(value, control[:, 0], rtol=1e-8, atol=1e-9)

    def test_power_at_each_end_of_a_real_feed_line(self):
        solution = solve(*_doublet(), frequency_hz=7.1e6, max_length_m=2.0)
        for z, out in ((15, -0.6852371), (1, 179.1575871)):
            f = box_flux(solution, center_m=(0, 0, z), half_size_m=0.5)
            # Independently integrated exterior values in default/evidence/feeder.csv.
            self.assertAlmostEqual(1e6 * f.outward_w, out, delta=0.00003)
            self.assertLess(abs(f.quadrature_change_w), 5e-9)
            expected = solution.accepted_power_w.item() if z == 1 else 0
            self.assertEqual(f.expected_w, expected)
            self.assertLess(abs(f.residual_w) / solution.accepted_power_w.item(), 0.004)
        historical = NEC2().solve(*_doublet(), frequency_hz=7.1e6, max_length_m=2.0)
        before = box_flux(historical, center_m=(0, 0, 15), half_size_m=(0.5, 0.5, 0.5))
        self.assertGreater(before.residual_w / historical.accepted_power_w.item(), 0.6)

    def test_apertures_and_closed_surface(self):
        bounds = np.array([[0.0, 2.0], [-1.0, 1.0]])
        holes = [(np.array(p), 0.1) for p in ((0.5, 0.2), (1.5, 0.2), (1.5, -0.4))]
        x, w = np.polynomial.legendre.leggauss(24)
        area = sum(
            a.sum()
            for tile, hole in _flux._tiles(bounds, holes)
            for _, a in _flux._samples(tile, hole, ((x + 1) / 2, w / 2))
        )
        self.assertAlmostEqual(area, 4 - 3 * pi * 0.1**2, delta=1e-10)
        solution = solve(*dipole(), frequency_hz=300e6, max_length_m=0.05)
        closed = box_flux(solution, center_m=(0, 0, 0), half_size_m=0.5)
        self.assertAlmostEqual(closed.outward_w / closed.expected_w, 1, delta=1e-4)

    def test_reject_ambiguous_cuts_before_sampling(self):
        s = solve(*dipole(), frequency_hz=300e6, max_length_m=0.05)
        with patch.object(type(s), "_near_fields", side_effect=AssertionError):
            for center, h, message in (
                ((0, 0, 0), -0.2, "half-length"),
                ((0, 0, 0), 0.005, "whole drive"),
                ((0, 0, 0), 0.25, "physical wire ends"),
                ((0.1, 0, 0), 0.1, "box edges|drive"),
                ((0, 0), 0.3, "three center"),
            ):
                with self.assertRaisesRegex(ValueError, message):
                    box_flux(s, center_m=center, half_size_m=h)
            for sample in (
                replace(s, _ground=PerfectGround()),
                replace(s, _hz=s.frequency_hz[None]),
            ):
                with self.assertRaises(ValueError):
                    box_flux(sample, center_m=(0, 0, 0), half_size_m=0.5)
            with self.assertRaisesRegex(ValueError, "orders"):
                box_flux(s, center_m=(0, 0, 0), half_size_m=0.5, orders=(10, 10))
            a, b = Point(0, 0, -0.01), Point(0, 0, 0.01)
            slant = solve(
                {
                    "l": wire(a, Point(0.1, 0, -0.3), radius=0.001),
                    "r": wire(b, Point(0, 0, 0.3), radius=0.001),
                },
                Voltage(a, b),
                frequency_hz=300e6,
                max_length_m=0.05,
            )
            with self.assertRaisesRegex(ValueError, "normal"):
                box_flux(slant, center_m=(0, 0, 0), half_size_m=0.1)
