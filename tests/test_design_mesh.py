"""Check physical support, voltage orientation and fixed cuts against the wire kernel."""

from dataclasses import FrozenInstanceError, replace
import sys
import unittest
from unittest.mock import patch

import numpy as np
import torch

from tests.fixtures import wires as reference
from tests.fixtures.antennas import dipole, doublet, yagi
from antsolve.design.mesh import _layout_for_mesh, compile_mesh, mesh_for
from antsolve.design.physical import Point, Soil, Voltage, wire
from antsolve.kernels import Plan
from antsolve.solvers.joint._routes import lower


def controls():
    """Independent physical routes for the original five one-volt controls."""
    arms = {"lower": (10,), "upper": (10,)}
    yield "half", *dipole(), arms
    yield "yagi", *yagi(), dict(arms, reflector=(21,), director=(21,))

    a, b = Point(0, 0, -0.025), Point(0, 0, 0)
    bend = {
        "vertical": wire(Point(0, 0, -0.25), a, radius=0.001),
        "horizontal": wire(b, Point(0.25, 0, 0), radius=0.001),
    }
    yield "bend", bend, Voltage(a, b), {"vertical": (9,), "horizontal": (10,)}

    a, b = Point(-0.25 / 21, 0, 0), Point(0.25 / 21, 0, 0)
    pair = {
        "left": wire(Point(-0.25, 0, 0), a, radius=0.001),
        "right": wire(b, Point(0.25, 0, 0), radius=0.001),
        "passive": wire(Point(-0.25, 0, 0.01), Point(0.25, 0, 0.01), radius=0.001),
    }
    yield "parallel_lines", pair, Voltage(a, b), {"left": (10,), "right": (10,), "passive": (21,)}

    station, _ = doublet()
    a, b = Point(0, -0.05, 1), Point(0, 0.05, 1)
    station["line_a"] = wire(a, station["left"].points[0], radius=0.001)
    station["line_b"] = wire(b, station["right"].points[0], radius=0.001)
    counts = {"line_a": (14,), "line_b": (14,), "left": (10,), "right": (10,)}
    yield "doublet", station, Voltage(a, b), counts


def readouts(plan, g):
    abc = plan.solve(g)[-1]
    (i,) = plan.feeds
    current = (abc[0] + abc[2])[i]
    voltage = plan.voltage[i]
    field = plan.field(g, abc, [0.23, 1.13, 2.2], [0.5, 2.8, 5.0])
    return voltage / current, 0.5 * (voltage * current.conj()).real, *field


class DesignMeshTests(unittest.TestCase):
    def test_original_support_impedance_signed_power_and_complex_fields(self):
        originals = reference.cases()
        for case, wires, source, counts in controls():
            with self.subTest(case=case):
                ref = Plan(originals[case])
                expected = ref.geometry()
                mesh = mesh_for(wires, source, counts=counts)
                plan, g = compile_mesh(
                    wires, source, mesh=mesh, ground=None, frequency_hz=ref.m.f * 1e6
                )
                self.assertEqual(plan.n, ref.n)
                self.assertEqual(plan.feeds, [plan.n - 1])
                for key in ("center", "direction", "length", "radius"):
                    torch.testing.assert_close(
                        getattr(g, key)[plan.feeds], getattr(expected, key)[ref.feeds]
                    )
                targets = readouts(ref, expected)
                for result, target in zip(readouts(plan, g), targets, strict=True):
                    torch.testing.assert_close(result, target, rtol=1e-8, atol=1e-10)

                # Reorient an ordinary wire, then independently reverse the
                # active span with its voltage. Both use fresh oriented meshes.
                name = next(iter(wires))
                reversed_wire = replace(wires[name], points=wires[name].points[::-1])
                reversed_drive = Voltage(source.plus, source.minus, -source.peak_v)
                for layout, drive in (
                    (wires | {name: reversed_wire}, source),
                    (wires, reversed_drive),
                ):
                    mesh = mesh_for(layout, drive, counts=counts)
                    trial = compile_mesh(
                        layout, drive, mesh=mesh, ground=None, frequency_hz=ref.m.f * 1e6
                    )
                    for result, target, tol in zip(
                        readouts(*trial), targets, (2e-5, 1e-8, 1e-6, 1e-6), strict=True
                    ):
                        torch.testing.assert_close(result, target, rtol=0, atol=tol)

    def test_intervals_on_a_stretched_route_and_distributed_drive(self):
        mesh = mesh_for(*doublet(), max_length_m=1, drive_parts=4)
        self.assertEqual(
            mesh.counts, {"line_a": (9, 5), "line_b": (9, 5), "left": (10,), "right": (10,)}
        )
        self.assertEqual(mesh.drive_weights, (0.25,) * 4)
        wires, source = doublet(arm=11.0, guide_x=3.2)
        source = replace(source, peak_v=2 - 1j, radius=0.002)
        self.assertEqual(mesh_for(wires, source, counts=mesh.counts, drive_parts=4), mesh)
        hz = torch.tensor([7.1e6, 14.2e6], dtype=torch.float64)
        plan, g = compile_mesh(
            dict(reversed(wires.items())),
            source,
            mesh=mesh,
            ground=Soil(13, 0.005),
            frequency_hz=hz,
        )
        self.assertEqual(
            (plan.m.f, plan.m.ground, plan.m.ge, plan.m.soil), (7.1, 0, 0, (13, 0.005))
        )
        self.assertEqual([w.n for w in plan.m.wires], [9, 5, 9, 5, 10, 10, 4])
        self.assertEqual(plan.m.wires[-1].radius, 0.002)
        self.assertEqual(plan.feeds, [48, 49, 50, 51])
        self.assertEqual(plan.voltage.tolist(), [0j] * 48 + [source.peak_v / 4] * 4)
        self.assertEqual(len(mesh.segments), plan.n)
        for i, seg in enumerate(mesh.segments):
            points = (source.minus, source.plus) if seg.wire is None else wires[seg.wire].points
            a, b = (p.xyz() for p in points[seg.leg : seg.leg + 2])
            for t, end in ((seg.start, -0.5), (seg.end, 0.5)):
                point = g.center[:, i] + end * g.length[:, i, None] * g.direction[i]
                torch.testing.assert_close(
                    point * g.wavelength[:, None], torch.lerp(a, b, t).expand(2, 3)
                )

    def test_reuse_requires_same_incidence_and_terminal_order(self):
        wires, source = doublet()
        mesh = mesh_for(wires, source, max_length_m=1.0)
        a, mid, b = wires["line_a"].points
        cases = [
            (wires, Voltage(source.plus, source.minus)),
            (wires, Voltage(mid, source.plus)),
            (wires | {"line_a": wire(a, b, radius=0.001)}, source),
            (wires | {"left": wire(*reversed(wires["left"].points), radius=0.001)}, source),
            (wires | {"line_a": wire(a, mid, Point(0, -0.05, 14), radius=0.001)}, source),
            ({name: w for name, w in wires.items() if name != "right"}, source),
        ]
        for i, (changed, drive) in enumerate(cases):
            with self.subTest(case=i), self.assertRaisesRegex(ValueError, "rebuild the mesh"):
                compile_mesh(changed, drive, mesh=mesh, ground=None, frequency_hz=7.1e6)

    def test_closed_route_with_a_drive_at_an_interior_tap(self):
        a, tap = Point(0, 0, 0), Point(0, 1, 0)
        terminal = Point(-0.1, 1, 0)
        wires = {
            "loop": wire(a, Point(1, 0, 0), Point(1, 1, 0), tap, a, radius=0.001),
            "lead": wire(terminal, Point(-1, 1, 0), radius=0.001),
        }
        source = Voltage(tap, terminal)
        mesh = mesh_for(wires, source, max_length_m=1)
        self.assertEqual([r.joints for r in mesh.routes], [(0, 1, 2, 3, 0), (4, 5), (3, 4)])
        plan, _ = compile_mesh(
            dict(reversed(wires.items())), source, mesh=mesh, ground=None, frequency_hz=7.1e6
        )
        # The driven segment touches two loop legs and the lead.
        (i,) = plan.feeds
        attached = {(int(index[i]), int(side[i])) for index, side, _ in plan.conn if side[i]}
        self.assertEqual(attached, {(2, -1), (3, -1), (4, 1)})

    def test_fixed_width_counts_are_normalized_even_on_replaced_routes(self):
        layout = dipole()
        initial = mesh_for(*layout, counts={"lower": (64,), "upper": (64,)})
        routes = tuple(replace(r, counts=(np.int8(r.counts[0]),)) for r in initial.routes)
        mesh = replace(initial, routes=routes)
        self.assertEqual(mesh, initial)
        self.assertTrue(all(type(r.counts[0]) is int for r in mesh.routes))
        plan, _ = compile_mesh(*layout, mesh=mesh, ground=None, frequency_hz=300e6)
        self.assertEqual(plan.n, 129)

    def test_cut_choices_and_ownership(self):
        counts = {"lower": (3,), "upper": (3,)}
        mesh = mesh_for(*dipole(), counts=counts)
        counts["upper"] = (4,)
        mesh.counts.clear()
        self.assertEqual(mesh.counts["upper"], (3,))
        with self.assertRaises(FrozenInstanceError):
            mesh.routes[0].counts = (5,)
        a, b, active = mesh.routes
        for bad in (
            (),
            (a, b, a),
            (a, a, b, active),
            (active, a, b, active),
            (a, b, replace(active, counts=(0,))),
            (a, b, replace(active, counts=(1, 2), joints=(1, 2, 3))),
            (a, b, replace(active, joints=[1, 2])),
            (a, b, replace(active, joints=(1, 4))),
            (a, b, replace(active, joints=(1, 1))),
            (replace(a, joints=(0, 0)), b, active),
            (replace(a, counts=()), b, active),
        ):
            with self.subTest(routes=bad), self.assertRaises(ValueError):
                replace(mesh, routes=bad)
        for kwargs in [
            {},
            dict(counts=counts, max_length_m=1.0),
            dict(counts={}),
            dict(counts=counts | {"extra": (1,)}),
            *(dict(max_length_m=value) for value in (0, -1, float("inf"), True)),
            *(
                dict(counts=counts | {"lower": value})
                for value in ((0,), (2.0,), (True,), (1, 2), 1)
            ),
            *(dict(counts=counts, drive_parts=value) for value in (0, False, 1.5)),
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                mesh_for(*dipole(), **kwargs)

    def test_equal_cuts_on_translated_runs_and_nonintegral_lengths(self):
        a, b = Point(0, 0, 0), Point(0.1, 0.2, 0)
        wires = {
            "a": wire(a, Point(0.3, 0, 0), radius=0.001),
            "b": wire(b, Point(0.4, 0.2, 0), radius=0.001),
            "c": wire(Point(0, 1, 0), Point(0.3000000001, 1, 0), radius=0.001),
        }
        mesh = mesh_for(wires, Voltage(a, b), max_length_m=0.1)
        self.assertEqual(mesh.counts, {"a": (3,), "b": (3,), "c": (4,)})

    def test_ground_requires_clearance_for_surfaces_and_drive(self):
        z = 0.0002
        a, b = Point(0, 0, z), Point(0.1, 0, z)
        wires = {
            "a": wire(Point(-1, 0, z), a, radius=0.0001),
            "b": wire(b, Point(1, 0, z), radius=0.0001),
        }
        source = Voltage(a, b)
        mesh = mesh_for(wires, source, max_length_m=0.1)
        opts = dict(ground=Soil(13, 0.005), frequency_hz=100e6, mesh=mesh)
        compile_mesh(wires, source, **opts)
        with self.assertRaisesRegex(ValueError, "clear the ground"):
            compile_mesh(wires, replace(source, radius=0.001), **opts)
        with self.assertRaisesRegex(ValueError, "clear the ground"):
            compile_mesh({k: replace(v, radius=0.001) for k, v in wires.items()}, source, **opts)

    def test_horizontal_wire_at_exactly_one_radius_touches_ground(self):
        def layout(z):
            a, b = Point(0, 0, z), Point(0.41, 0, z)
            wires = {
                "left": wire(Point(-0.41, 0, z), a, radius=0.01),
                "right": wire(b, Point(0.82, 0, z), radius=0.01),
            }
            return wires, Voltage(a, b)

        mesh = mesh_for(*layout(0.01), max_length_m=0.5)
        opts = dict(ground=Soil(13, 0.005), frequency_hz=7.1e6, mesh=mesh)
        with self.assertRaisesRegex(ValueError, "clear the ground"):
            compile_mesh(*layout(0.01), **opts)
        compile_mesh(*layout(np.nextafter(0.01, 1.0)), **opts)

    def test_numpy_soil_retains_complex_ground_reflection(self):
        wires, source = doublet()
        mesh = mesh_for(wires, source, max_length_m=1.0)
        eps, sigma = np.float32(13), np.float32(0.005)

        def current(soil):
            plan, g = compile_mesh(wires, source, mesh=mesh, ground=soil, frequency_hz=7.1e6)
            a, _, c = plan.solve(g)[-1]
            return (a + c)[plan.feeds]

        torch.testing.assert_close(
            current(Soil(eps, sigma)), current(Soil(float(eps), float(sigma))), rtol=0, atol=0
        )

    def test_numpy_drive_uses_double_precision_for_distributed_voltages(self):
        wires, source = dipole()
        source = replace(source, peak_v=np.complex64(-3 + 4j))
        mesh = mesh_for(wires, source, max_length_m=0.05, drive_parts=np.int32(7))
        plan, _ = compile_mesh(wires, source, mesh=mesh, ground=None, frequency_hz=300e6)
        self.assertEqual(plan.voltage[plan.feeds].tolist(), [(-3 + 4j) * (1 / 7)] * 7)

    def test_independent_tip_near_an_interior_node_depends_on_the_cuts(self):
        a, b = Point(1, 0, 0), Point(1.2, 0, 0)
        wires = {
            "left": wire(Point(0, 0, 0), a, radius=1e-5),
            "right": wire(b, Point(2, 0, 0), radius=1e-5),
            "tip": wire(Point(0.5, 0.0004, 0), Point(0.5, 0.1, 0), radius=1e-5),
        }
        source = Voltage(a, b)

        def trial(n):
            mesh = mesh_for(wires, source, counts={"left": (n,), "right": (1,), "tip": (1,)})
            return compile_mesh(wires, source, mesh=mesh, ground=None, frequency_hz=7.1e6)

        # The tip clears the wire surface. At the middle node of the left leg,
        # a 0.4 mm gap lies inside the tolerance for 0.5 m segments.
        with self.assertRaisesRegex(ValueError, "new wire contact"):
            trial(2)
        plan, _ = trial(4)
        self.assertEqual(plan.n, 7)

    def test_plane_frequency_and_kernel_node_guards(self):
        wires, source = dipole()
        mesh = mesh_for(wires, source, max_length_m=1.0)
        for ground in (Soil(13, 0.005), 0):
            with self.assertRaisesRegex(ValueError, "ground"):
                compile_mesh(wires, source, mesh=mesh, ground=ground, frequency_hz=300e6)
        for hz in (
            0.0,
            1j,
            torch.tensor([]),
            torch.tensor([1j]),
            torch.tensor([True]),
            torch.tensor([1.0, -1.0]),
            torch.ones(2, 1),
        ):
            with self.subTest(hz=hz), self.assertRaises(ValueError):
                compile_mesh(wires, source, mesh=mesh, ground=None, frequency_hz=hz)
        # Two separate thin wires can still violate the kernel's node tolerance.
        wires = {name: replace(w, radius=1e-5) for name, w in wires.items()}
        wires["near"] = wire(Point(0.0001, 0, -0.25), Point(0.0001, 0, 0.25), radius=1e-5)
        mesh = mesh_for(wires, source, max_length_m=1.0)
        with self.assertRaisesRegex(ValueError, "new wire contact"):
            compile_mesh(wires, source, mesh=mesh, ground=None, frequency_hz=300e6)

    def test_live_radius_coordinates_and_frequency(self):
        mesh = mesh_for(*dipole(), counts={"lower": (10,), "upper": (10,)}, drive_parts=3)

        def resistance(x):
            wires, source = dipole(0.5 * x[0])
            radius = 0.001 * x[1]
            wires = {name: replace(w, radius=radius) for name, w in wires.items()}
            hz = x.new_tensor([270e6, 320e6]) * x[2]
            plan, g = compile_mesh(wires, source, mesh=mesh, ground=None, frequency_hz=hz)
            a, _, c = plan.solve(g)[-1]
            return (a + c)[..., plan.feeds].mean(-1).reciprocal().real

        x = torch.ones(3, dtype=torch.float64, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(resistance, x, eps=1e-5, rtol=1e-4))

    def test_round_subdivision_keeps_graded_cuts_and_matches_the_tube(self):
        wires, source = dipole()
        wires = wires | {"rod": wire(Point(0.2, 0, -0.15), Point(0.2, 0, 0.15), radius=0.001)}

        def ends(mesh):
            return [s.end for s in mesh.segments if s.wire == "rod"]

        for n in (3, 4):
            with self.subTest(n=n):
                counts = {"lower": (3,), "upper": (3,), "rod": (n,)}
                seed = mesh_for(wires, source, counts=counts, drive_parts=2, round_orders={"rod": 0})
                fine = seed.subdivide(wire_factor=2, drive_factor=3)
                self.assertEqual(fine, seed.subdivide(drive_factor=3).subdivide(wire_factor=2))
                self.assertEqual((fine.counts["rod"], fine.drive_parts), ((2 * n,), 6))
                self.assertEqual(ends(fine)[1::2], ends(seed))
                middles = [(s.start + s.end) / 2 for s in seed.segments if s.wire == "rod"]
                np.testing.assert_allclose(ends(fine)[0::2], middles, rtol=1e-14)
                (tube,) = lower(_layout_for_mesh(wires, source, fine), fine)
                np.testing.assert_allclose(
                    np.cumsum(tube.surface.length), 0.3 * np.array(ends(fine)), rtol=1e-13
                )

    def test_round_chain_past_the_panel_limit_is_rejected_before_expansion(self):
        wires, source = dipole()
        orders = {"lower": 0, "upper": 0}
        for factor, arm in ((1, 16384), (8192, 2), (sys.maxsize, 2)):
            with self.subTest(factor=factor):
                mesh = mesh_for(
                    wires,
                    source,
                    counts={"lower": (arm,), "upper": (arm,)},
                    drive_parts=2,
                    round_orders=orders,
                ).subdivide(wire_factor=factor)
                with (
                    patch(
                        "antsolve.solvers.joint.round.Path",
                        side_effect=AssertionError("panel expansion started"),
                    ),
                    self.assertRaisesRegex(ValueError, "panels must be an integer from 1 to 32768"),
                ):
                    lower(_layout_for_mesh(wires, source, mesh), mesh)

    def test_length_limit_holds_on_graded_round_legs(self):
        wires, source = dipole()
        wires = wires | {"rod": wire(Point(0.2, 0, -0.15), Point(0.2, 0, 0.15), radius=0.001)}
        mesh = mesh_for(wires, source, max_length_m=0.05, round_orders={"rod": 0})
        longest = max(s.end - s.start for s in mesh.segments if s.wire == "rod")
        self.assertLessEqual(0.3 * longest, 0.05)
        thin = mesh_for(wires, source, max_length_m=0.05)
        self.assertEqual(mesh.counts["lower"], thin.counts["lower"])
        self.assertEqual(replace(thin, round_factor=2), thin)
        with self.assertRaisesRegex(ValueError, "multiples of round_factor"):
            replace(mesh, round_factor=5)

    def test_bent_round_chain_is_rejected_at_the_radius_scale(self):
        wires, source = dipole()
        bend = Point(1e-7, 5e-7, 1)
        wires = wires | {"rod": wire(Point(0, 0, 1), bend, Point(1000, 0, 1), radius=1e-8)}
        counts = {"lower": (3,), "upper": (3,), "rod": (1, 2)}
        mesh = mesh_for(wires, source, counts=counts, round_orders={"rod": 0})
        with self.assertRaisesRegex(ValueError, "straight and collinear"):
            lower(_layout_for_mesh(wires, source, mesh), mesh)

    def test_routed_guide_slope_matches_independent_trial_geometries(self):
        mesh = mesh_for(*doublet(), max_length_m=1.0)
        x = torch.tensor(3.0, dtype=torch.float64, requires_grad=True)
        plan, g = compile_mesh(
            *doublet(guide_x=x), mesh=mesh, ground=Soil(13, 0.005), frequency_hz=7.1e6
        )
        z = readouts(plan, g)[0]
        (slope,) = torch.autograd.grad(z.real, x)
        h = 0.0001
        fd = (reference.resistance(3 + h, 1, 7.1) - reference.resistance(3 - h, 1, 7.1)) / (2 * h)
        torch.testing.assert_close(slope, fd, rtol=1e-6, atol=1e-7)
