"""Geometry, field normalization and nested-box checks for doublet flux."""

from dataclasses import replace
from itertools import product
from math import pi
import unittest

import numpy as np

from antsolve.kernels import NEC2, Plan, fields
from antsolve.solvers.fields import field as integrated_field
from tests.fixtures.wires import cases, doublet
from tests.reference import flux, sinusoidal
from tests.reference.evaluate import sphere


class DoubletFlux(unittest.TestCase):
    def test_faces_have_the_correct_apertures_and_normals(self):
        for spacing, upper in product((0.05, 0.10), (False, True)):
            model = doublet(5, 7, spacing=spacing)
            half = 0.5
            points, areas = flux.box(model, upper, half, 24)
            center = np.array([0, 0, 15 if upper else 1])
            holes = {(2, -1): 2, (0, -1): 1, (0, 1): 1} if upper else {(2, 1): 2}
            for axis, sign in product(range(3), (-1, 1)):
                weights = sign * areas[:, axis]
                inside = weights > 0
                np.testing.assert_allclose(points[inside, axis] - center[axis], sign * half)
                area = 4 * half**2 - holes.get((axis, sign), 0) * pi * 1e-6
                self.assertAlmostEqual(weights[inside].sum(), area, delta=1e-9)
            # Wrongly reusing the 10 cm holes at 5 cm can have the right area.
            for wire in model.wires:
                offset = points - wire.a
                d = np.subtract(wire.b, wire.a)
                t = np.clip((offset @ d) / (d @ d), 0, 1)
                self.assertGreater(
                    np.linalg.norm(offset - t[:, None] * d, axis=1).min(), wire.radius
                )

    def test_direct_integrals_against_tighter_backend_projection(self):
        p = Plan(doublet(5, 7, spacing=0.05))
        g = p.geometry()
        abc = sinusoidal.solve(p, g).abc
        xyz = np.array([[0.006, 0.025, 14.65], [0.25, 0.027, 15.003], [0.04, -0.02, 1.2]])
        profile = replace(
            NEC2, romberg_tolerance=1e-8, field_scale=NEC2.eta / (4 * pi * NEC2.two_pi)
        )
        reference = fields(g, abc, xyz, profile=profile)
        for calculated, expected in zip(flux.project(g, [abc], xyz, 18), reference, strict=True):
            np.testing.assert_allclose(calculated[:, 0], expected, rtol=1e-8, atol=1e-10)

    def test_unpierced_cube_recovers_radiation(self):
        dipole = cases()["half"]
        wire = replace(dipole.wires[0], a=(0, 0, 0.75), b=(0, 0, 1.25))
        p = Plan(replace(dipole, wires=(wire,)))
        g = p.geometry()
        currents = [sinusoidal.solve(p, g, testing=m).abc for m in ("center", "galerkin")]
        self.assertLessEqual(abs(p.voltage.sum().item() - 1), 1e-12)
        theta, phi, weights = sphere(24)
        far = []
        for abc in currents:
            values = integrated_field(g, theta, phi, abc=abc)
            density = values.abs().square().sum(-1) / (2 * NEC2.eta)
            far.append(1e6 * (density @ density.new_tensor(weights)).item())  # microwatts
        result = flux.outward(g, currents, flux.box(p.m, False, 0.7, 12), 18)
        np.testing.assert_allclose(result, far, rtol=1e-11)

    def test_upper_shell_with_opposing_strip_fluxes(self):
        p = Plan(doublet(5, 7, spacing=0.05))
        g = p.geometry()
        abc = sinusoidal.solve(p, g).abc

        def flow(grid):
            return flux.outward(g, [abc], grid, 14)[0]

        inner, outer = (flow(flux.box(p.m, True, w, 12)) for w in (0.3, 0.5))
        line, arms = (flow(flux.strips(p.m, s, 0.3, 0.5, 12)) for s in ("upper_line", "arms"))
        self.assertLess(line, -4)
        self.assertGreater(arms, 4)
        self.assertAlmostEqual(outer - inner, line + arms, delta=2e-4)
