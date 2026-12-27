"""Reversing a wire cannot choose the side of a ground-reaction derivative."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver, parse_program
from antsolve.design import Point, Soil, Voltage, mesh_for, solve, wire
from antsolve.kernels import Plan, somnec
from antsolve.solvers.integrals import assembly, soil, windows
from antsolve.solvers.kernels import _wire_plan
from antsolve.solvers.problem import Conditions, Sampling, Wires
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

    def test_fixed_rod_is_not_replayed_and_gradients_match_the_full_replay(self):
        def layout(gap, radius, lift=0.0):
            # Only the radius of the left arm varies. Moving the terminal
            # that the right arm shares with the voltage span changes both.
            z = 0.05 + lift
            a, b = Point(-0.01, 0, z), Point(gap, 0, z)
            return {
                "left": wire(Point(-0.25, 0, z), a, radius=radius),
                "right": wire(b, Point(0.25, 0, z), radius=0.001),
                "rod": wire(Point(-0.2, 0.06, z), Point(0.2, 0.06, z), radius=0.001),
            }, Voltage(a, b, radius=0.001)

        # Open ends are refined internally, giving more than 512 pairs that
        # touch a live interval. All of them are low enough for the table.
        mesh = mesh_for(*layout(0.01, 0.001), counts={"left": (3,), "right": (3,), "rod": (4,)})

        def derivatives(lift):
            gap = torch.tensor(0.01, dtype=torch.float64, requires_grad=True)
            radius = torch.tensor(0.001, dtype=torch.float64, requires_grad=True)
            rows, rod = [], []

            def replay(recompute, value, *coordinates):
                rows.append(len(value))
                return original(recompute, value, *coordinates)

            def wire_map(plan, g, trial, **options):
                # Only the rod lies off the plane y = 0.
                rod.append((g.center[:, 1] > 0).sum().item())
                return mapped(plan, g, trial, **options)

            original, mapped = assembly.replay, assembly.wire_map
            with (
                patch.object(assembly, "replay", replay),
                patch.object(assembly, "wire_map", wire_map),
            ):
                z = (
                    DefaultSolver()
                    .solve(
                        *layout(gap, radius, lift),
                        mesh=mesh,
                        frequency_hz=300e6,
                        ground=Soil(13, 0.005),
                        ground_model="sommerfeld",
                    )
                    .impedance_ohm
                )
            slopes = [
                torch.stack(torch.autograd.grad(part, (gap, radius), retain_graph=True))
                for part in (z.real, z.imag)
            ]
            return z.detach(), torch.stack(slopes), sum(rows), rod[0]

        value, slopes, replayed, rod = derivatives(0.0)
        # A live height of zero on every point leaves no fixed interval, so
        # the same values and derivatives come from replaying every pair.
        zero = torch.zeros((), dtype=torch.float64, requires_grad=True)
        control, expected, everything, _ = derivatives(zero)
        self.assertGreater(everything, 512)
        # Exactly the pairs of two rod intervals are fixed.
        self.assertGreater(rod, 0)
        self.assertEqual(replayed, everything - rod**2)
        torch.testing.assert_close(value, control, rtol=1e-12, atol=0)
        self.assertGreater(expected.abs().min(), 0)
        torch.testing.assert_close(slopes, expected, rtol=1e-8, atol=1e-8)

    def test_function_transforms_keep_every_interval_live(self):
        # Inside nested transforms a coordinate reports only the innermost
        # level. A rod that the outer level moves looks fixed there, and
        # freezing it would drop the mixed derivative.
        ground = (13.0, 0.005)
        conditions = Conditions(ground=ground, sommerfeld_table=somnec.generate(*ground, 300))
        sampling = Sampling.from_counts((3, 3), 1)
        up = torch.tensor([0.0, 0.0, 1.0], dtype=torch.float64)

        def mask(dipole, rod):
            ends = [(x, y, z) for y, z in ((0.0, dipole), (0.06, rod)) for x in (-0.2, 0.2)]
            points = tuple(up.new_tensor([x, y, 0.0]) + z * up for x, y, z in ends)
            radius = up.new_tensor(0.001)
            wires = Wires(points, ((0, 1), (2, 3)), (radius, radius))
            return _wire_plan(wires, sampling, 300e6, conditions, integrated=True)[2]

        # Ordinary reverse mode on the dipole alone does leave the rod fixed.
        dipole, rod = up.new_tensor([0.09, 0.05])
        live = mask(dipole.clone().requires_grad_(), rod)
        self.assertTrue(live.any())
        self.assertFalse(live.all())
        seen = []

        def loss(dipole, rod):
            seen.append(mask(dipole, rod))
            return dipole * rod

        mixed = torch.func.grad(torch.func.grad(loss, 0), 1)(dipole, rod)
        self.assertEqual(mixed.item(), 1.0)
        self.assertEqual(seen, [None])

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

    def test_self_image_sign_cut_and_rotation(self):
        # The second row rotates the first onto x. Reverse the receiver
        # in the third row to check the opposite projection as well.
        u = torch.tensor(
            [[0.36, 0.48, 0.8], [0.6, 0, 0.8], [-0.36, -0.48, -0.8]], dtype=torch.float64
        )
        v = u[[0, 1, 0]] * u.new_tensor([1, 1, -1])
        d = u.new_tensor([[0, 0, 0.2]] * 3, requires_grad=True)
        size = u.new_full((3,), 0.02)
        image = windows.Pair(d, u, v, size, size, size / 10, torch.arange(3))

        # Reproduce a product residual even on CPUs without fused arithmetic.
        cross = torch.linalg.cross

        def residual(x, y):
            result = cross(x, y)
            if y is u:
                result = result + u[:, 1:2] * u.new_tensor([0, 0, 1e-18])
            return result

        with patch.object(torch.linalg, "cross", residual):
            cut = soil._soil_cuts(image)[2]
        torch.testing.assert_close(cut, size, atol=0, rtol=0)
        torch.testing.assert_close(torch.autograd.grad(cut.sum(), d)[0], torch.zeros_like(d))

        model = parse_program(SKEW).executions[0].model
        plan = Plan(model, kh=None, ground_table=somnec.generate(*model.soil, model.f))
        block = soil.sommerfeld(plan, image.select([0, 1]), paired=True)
        torch.testing.assert_close(block[0], block[1], atol=1e-10, rtol=1e-10)
        skew, axial, _ = torch.autograd.grad(block.real.sum(), d)[0]
        rotation = u.new_tensor([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]])
        torch.testing.assert_close(skew, rotation @ axial, atol=1e-8, rtol=1e-9)

    def test_moving_sign_cut(self):
        # With v along x the root is -dy/uy, even for a tiny resolved uy.
        u = torch.tensor([[0, 1, 0], [1, 1e-18, 0]], dtype=torch.float64)
        v = u.new_tensor([[1, 0, 0]] * 2)
        d = u.new_tensor([[0.03, -0.006, 0.1], [0.03, -6e-21, 0.1]], requires_grad=True)
        size = u.new_full((2,), 0.02)
        image = windows.Pair(d, u, v, size, size, size / 10, torch.arange(2))
        cut = soil._soil_cuts(image)[2]
        torch.testing.assert_close(cut, u.new_full((2,), 0.006), atol=0, rtol=1e-14)
        (slope,) = torch.autograd.grad(cut.sum(), d)
        torch.testing.assert_close(slope[:, 1], -1 / u[:, 1], atol=0, rtol=1e-14)

    def test_paired_full_weight_removes_the_sign_cut(self):
        # Row 0 is an offset, nearly vertical pair. Its tiny projections
        # are perpendicular, so the projected determinant az = 1e-20 is
        # nonzero and the sign root sits exactly at s = 0 with slope -1/uy.
        # Row 1 is its vertical projection. Row 2 repeats row 0 with the
        # lower source end less than two radii above the ground. Row 3 is
        # a resolved crossing of horizontal wires.
        tiny = 1e-10
        u = torch.tensor([[0, tiny, 1], [0, 0, 1], [0, tiny, 1], [0, 1, 0]], dtype=torch.float64)
        v = u.new_tensor([[tiny, 0, -1], [0, 0, -1], [tiny, 0, -1], [1, 0, 0]])
        d = u.new_tensor(
            [[0.03, 0, 0.2], [0.03, 0, 0.2], [0.03, 0, 0.043], [0.03, -0.006, 0.1]],
            requires_grad=True,
        )
        size = u.new_full((4,), 0.02)
        image = windows.Pair(d, u, v, size, size, size / 10, torch.arange(4))
        az = torch.linalg.cross(v, u)[:, 2]
        self.assertEqual((az != 0).tolist(), [True, False, True, True])

        # The one-sided calculation keeps every genuine crossing.
        single = soil._soil_cuts(image)[2]
        expected = u.new_tensor([0, 0.02, 0, 0.006])
        torch.testing.assert_close(single, expected, atol=0, rtol=1e-14)
        (slope,) = torch.autograd.grad(single.sum(), d)
        steep = u.new_tensor([-1 / tiny, 0, -1 / tiny, -1])
        torch.testing.assert_close(slope[:, 1], steep, atol=0, rtol=1e-14)

        # Rows 0, 1 and 3 clear the ground by two radii at both source
        # ends, which proves full weight for any shift. The bound does
        # not look at the actual drop, so the low row keeps its cut.
        both = soil._soil_cuts(image, True)[2]
        torch.testing.assert_close(both, u.new_tensor([0.02, 0.02, 0, 0.02]), atol=0, rtol=0)
        (slope,) = torch.autograd.grad(both.sum(), d)
        kept = steep * u.new_tensor([0, 0, 1, 0])
        torch.testing.assert_close(slope[:, 1], kept, atol=0, rtol=1e-14)
        # The premise of the proof: exactly one half at any receiver point.
        rows = torch.tensor([0, 1, 3]).repeat_interleave(41)
        s = torch.linspace(-1, 1, 41, dtype=torch.float64).repeat(3) * 0.02
        p = image.select(rows)
        weight = soil._opposite(p.delta + s[:, None] * p.u, p)
        self.assertTrue((weight == 0.5).all())

        # Without the cut the nearly vertical pair follows its projection.
        model = parse_program(SKEW).executions[0].model
        plan = Plan(model, kh=None, ground_table=somnec.generate(*model.soil, model.f))
        block = soil.sommerfeld(plan, image.select([0, 1]), paired=True)
        torch.testing.assert_close(block[0], block[1], atol=1e-9, rtol=1e-7)
        for part in (block.real, block.imag):
            near, vertical = torch.autograd.grad(part.sum(), d, retain_graph=True)[0][:2]
            self.assertGreater(vertical.abs().max(), 0)
            torch.testing.assert_close(near, vertical, atol=1e-7, rtol=1e-6)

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

    def test_norton_panels_resolve_the_rotating_normal(self):
        # The receiver passes the image axis at a twentieth of a radius,
        # where the shift normal turns by almost pi. Row 1 meets the axis.
        u = torch.tensor([[0.0, 1, 0]] * 2, dtype=torch.float64)
        v = u.new_tensor([[1, 0, 0]] * 2)
        d = u.new_tensor([[0.3, 0, 1e-4], [0.3, 0, 0]])
        size = u.new_full((2,), 0.02)
        image = windows.Pair(d, u, v, size, size, size / 10, torch.arange(2))

        def resolved(**kwargs):
            i, mid, half = windows.panels(image, **kwargs)
            covered = torch.zeros_like(size).index_add(0, i, half)
            torch.testing.assert_close(covered, size, atol=0, rtol=1e-14)
            keep = i == 0
            ends = [d[0] + s[keep, None] * u[0] for s in (mid - half, mid + half)]
            n = [torch.nn.functional.normalize(torch.linalg.cross(v[:1], x), dim=1) for x in ends]
            return (n[0] * n[1]).sum(-1).min().item(), half[~keep].min().item()

        # The radius alone stops at a panel spanning 85 degrees of turn.
        self.assertLess(resolved()[0], 0.1)
        # width <= ratio**2 * rho2 bounds the tangent of the turn by 1.13.
        cosine, smallest = resolved(norton=True)
        self.assertGreater(cosine, 0.6)
        # Refinement ends at the aligned fallback instead of the axis.
        self.assertGreater(smallest, 1e-6)
        self.assertLess(smallest, 4.5e-6)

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
