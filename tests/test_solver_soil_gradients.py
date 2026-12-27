"""Reversing a wire cannot choose the side of a ground-reaction derivative."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from antsolve import parse_program
from antsolve.design import Point, Soil, Voltage, mesh_for, solve, wire
from antsolve.kernels import Plan, somnec
from antsolve.solvers.integrals import assembly, soil, windows
from tests.test_solver_spectrum import direct

SKEW = """CE
GW 1 1 -.04 0 .05 0 0 .05 .001
GW 2 1 .02 .01 .05 .06 .01 .05 .001
GE
GN 2 0 0 0 13 .005
FR 0 1 0 0 299.8
EX 0 1 1 0 1
XQ
EN
"""


class SoilGradients(unittest.TestCase):
    def test_straight_dipole_with_one_moving_tip(self):
        # Hold the source fixed, including its orientation. Reversing both
        # passive arms used to change the sign of the sideways derivative.
        def layout(y, reverse):
            a, b = Point(-0.01, 0, 0.05), Point(0.01, 0, 0.05)

            def arm(start, end):
                return wire(*(end, start) if reverse else (start, end), radius=0.001)

            return {
                "left": arm(Point(-0.25, 0, 0.05), a),
                "right": arm(b, Point(0.25, y, 0.05)),
            }, Voltage(a, b)

        def evaluate(y, reverse=False):
            return solve(
                *layout(y, reverse),
                mesh=meshes[reverse],
                frequency_hz=300e6,
                ground=Soil(13, 0.005),
                ground_model="sommerfeld",
            ).impedance_ohm

        meshes = [
            mesh_for(*layout(0.0, rev), counts={"left": (3,), "right": (3,)})
            for rev in (False, True)
        ]
        y = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        straight = evaluate(y)
        backward = evaluate(y, True)
        torch.testing.assert_close(straight, backward, rtol=0.0, atol=1e-9)
        for z in (straight, backward):
            (dr,) = torch.autograd.grad(z.real, y, retain_graph=True)
            (dx,) = torch.autograd.grad(z.imag, y)
            self.assertLess(abs(complex(dr.item(), dx.item())), 1e-8)
        # A centered difference alone misses an even cusp. Each side
        # must approach zero independently as the step decreases.
        for sign in (-1, 1):
            slopes = [abs((evaluate(sign * h).item() - straight.item()) / h) for h in (1e-5, 1e-6)]
            self.assertLess(slopes[1], 0.01)
            self.assertLess(slopes[1], 0.2 * slopes[0])

    def test_skew_image_and_yaw_derivative_against_independent_spectrum(self):
        model = parse_program(SKEW).executions[0].model
        grid = somnec.generate(*model.soil, model.f)
        plan = Plan(model, kh=None, ground_table=grid)
        g = plan.geometry()

        def geometry(yaw):
            tilt = yaw.new_tensor(0.25)
            u = torch.stack((yaw.cos() * tilt.cos(), yaw.sin() * tilt.cos(), tilt.sin()))
            return replace(g, direction=torch.stack((g.direction[0], u)))

        def reference(yaw, order=18, count=64):
            # This low pair needs a longer evanescent tail. The reference
            # integrates axial line currents and uses no SOMNEC samples.
            ends = (0, 1, 2, 3, 3.4, 3.7, 4.5, 6, 9, 13, 18, 25, 36, 52, 80)
            return direct(geometry(yaw), grid.epsc, order=order, count=count, ends=ends)[:3, 3:]

        def block(yaw, current=plan, spectral=True):
            h = assembly.fields(current, geometry(yaw), spectral=spectral)[1]
            return ((h + h.mT) / 2)[:3, 3:]

        yaw = g.length.new_tensor(0.5)
        h = 1e-5
        exact = reference(yaw, 28, 80)
        df = (reference(yaw + h) - reference(yaw - h)) / (2 * h)

        def relative(a, b):
            return np.linalg.norm(a - b) / np.linalg.norm(b)

        self.assertLess(relative(reference(yaw), exact), 1e-8)
        result, tangent = torch.func.jvp(block, (yaw,), (torch.ones_like(yaw),))
        self.assertLess(relative(result.numpy(), exact), 5e-4)
        self.assertLess(relative(tangent.numpy(), df), 2e-4)
        torch.testing.assert_close(
            tangent, (block(yaw + h) - block(yaw - h)) / (2 * h), atol=2e-8, rtol=1e-7
        )
        # A cutoff outside the geometry selects the one-sided table
        # control without invoking the current-element approximation.
        cutoff = Plan(model, kh=0.5, ground_table=grid)
        torch.testing.assert_close(
            block(yaw, cutoff), block(yaw, spectral=False), atol=1e-12, rtol=1e-11
        )

    def test_paired_radii_average_both_sides_in_and_out_of_vertical_planes(self):
        model = parse_program(SKEW).executions[0].model
        plan = Plan(model, kh=None, ground_table=somnec.generate(*model.soil, model.f))
        c, s = np.cos(0.3), np.sin(0.3)
        rows = [
            # Image displacement, receiver tangent and image direction.
            ((0.03, 0, 0.1), (1, 0, 0), (c, 0, s)),  # skew in the plane y = 0
            ((0, 0.03, 0.1), (0, 1, 0), (0, c, s)),  # skew in the plane x = 0
            ((0.03, 0.02, 0.1), (1, 0, 0), (1, 0, 0)),  # parallel, out of plane
            # In x = 0, but the aligned shift of a vertical source is along y.
            ((0, 3e-6, 0.1), (0, 0, 1), (0, 0, -1)),
            ((0, 0, 0.1), (0, 0, 1), (0, 0, -1)),  # collinear, shifted along y
        ]
        d, u, v = (torch.tensor(x, dtype=torch.float64) for x in zip(*rows))
        size = torch.full((len(rows),), 0.02, dtype=torch.float64)
        image = windows.Pair(d, u, v, size, size, size / 10, torch.arange(len(rows)))
        # Every node here is far above the ground, so the pair is the plain
        # mean of two one-sided results. Cuts and damping use the radius
        # squared. Only the transverse shift changes sign.
        single = soil.sommerfeld(plan, image)
        mean = 0.5 * (single + soil.sommerfeld(plan, image._replace(a=-image.a)))
        actual = soil.sommerfeld(plan, image, paired=True)
        torch.testing.assert_close(actual, mean, rtol=1e-11, atol=1e-11)
        self.assertGreater((actual[2] - single[2]).norm(), 1e-6 * single[2].norm())

        # Moving a wire out of its plane changes the single ray to first
        # order. Active coordinates must keep both samples, whose mean is even.
        out = torch.tensor([[0.0, 1, 0], [1, 0, 0]], dtype=torch.float64)
        fixed = image.select([0, 1])

        def slopes(paired):
            def moved(shift):
                pair = fixed._replace(delta=fixed.delta + shift[:, None] * out)
                return torch.view_as_real(soil.sommerfeld(plan, pair, paired=paired))

            zero = torch.zeros(2, dtype=torch.float64, requires_grad=True)
            forward = torch.func.jvp(moved, (zero.detach(),), (torch.ones_like(zero),))[1]
            return forward, torch.autograd.grad(moved(zero).sum(), zero)[0]

        for even, odd in zip(slopes(True), slopes(False), strict=True):
            self.assertLess(even.abs().max(), 1e-6 * odd.abs().max())

    def test_opposite_ray_clears_the_surface(self):
        # A horizontal source and image displacement (0,3z/4,z) give
        # exactly 0.6 radii of vertical displacement for either sample.
        z = torch.tensor([0.3, 0.6, 0.9, 1.2, 1.5], dtype=torch.float64, requires_grad=True)
        a = torch.full_like(z, 0.001)
        delta = (a * z)[:, None] * z.new_tensor([0, 0.75, 1])
        axis = z.new_tensor([1, 0, 0]).expand_as(delta)
        image = windows.Pair(delta, axis, axis, a, a, a, torch.arange(len(z)))
        weight = soil._opposite(delta, image)
        self.assertTrue(0 < weight[2] < 0.5)
        edge = [0, 1, 3, 4]
        torch.testing.assert_close(
            weight[edge], z.new_tensor([0.0, 0.0, 0.5, 0.5]), atol=1e-13, rtol=0
        )
        (slope,) = torch.autograd.grad(weight.sum(), z)
        torch.testing.assert_close(slope[edge], torch.zeros_like(slope[edge]), atol=1e-12, rtol=0)
