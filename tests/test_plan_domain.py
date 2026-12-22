"""Tensor geometry overrides keep a plan's discrete basis decisions fixed."""

from dataclasses import replace
import math
from pathlib import Path
import unittest

import torch

from antsolve import Unsupported, parse_program
from antsolve.compat import wire_plan
from antsolve.kernels import Plan

PAIRS = """GW 1 4 0 0 -.24 0 0 0 .001
GW 2 4 0 0 0 0 0 .24 .001"""
SEPARATE = """GW 1 4 -.24 0 0 .24 0 0 .001
GW 2 4 0 .1 0 0 .24 0 .001"""


def plan(geometry=PAIRS, ge=0, setup=""):
    text = f"CE\n{geometry}\nGE {ge}\n{setup}EX 0 1 4 0 1\nXQ\nEN\n"
    return Plan(parse_program(text).executions[0].model)


class PlanDomainTests(unittest.TestCase):
    def test_single_field_angle_keeps_solutions_separate(self):
        wire = "GW 1 11 0 0 .25 0 0 .75 .001"
        frequencies = [200e6, 300e6]
        for setup in ("", "GN 1\n", "GN 0 0 0 0 13 .005\n"):
            p = plan(wire, setup=setup)
            g = p.geometry(frequency_hz=frequencies)
            abc = p.solve(g)[-1]
            theta = torch.tensor(math.pi / 3, dtype=torch.float64, requires_grad=True)
            field = p.field(g, abc, theta, 0.7)
            self.assertEqual(field[0].shape, (2, 1))
            for i, frequency in enumerate(frequencies):
                gi = p.geometry(frequency_hz=frequency)
                other = p.field(gi, p.solve(gi)[-1], [math.pi / 3], [0.7])
                for values, expected in zip(field, other, strict=True):
                    torch.testing.assert_close(values[i], expected)
            (dtheta,) = torch.autograd.grad(field[0].abs().sum(), theta)
            self.assertTrue(torch.isfinite(dtheta) and dtheta.abs() > 0)
            pair = p.field(g, abc, [math.pi / 3, 0.5], 0.7)
            torch.testing.assert_close(pair[0][:, :1], field[0])
            with self.assertRaisesRegex(ValueError, "angle"):
                p.field(g, abc, 1j, 0.7)
            with self.assertRaisesRegex(ValueError, "theta"):
                p.field(g, abc, [0, 0.5], [0, 1.2, 2])

    def test_geometry_dependent_loads_require_matching_symmetric_segments(self):
        wire = "CE\nGW 1 11 .1 0 -.25 .1 0 .25 .001\n"
        for repeat in ("GX 1 100", "GR 1 2"):
            for kind in (2, 3, 4, 5):
                controls = f"GE\nLD {kind} 0 0 0 1000\nEX 0 2 6 0 1\nXQ\nEN\n"
                p = wire_plan(parse_program(wire + repeat + "\n" + controls))
                self.assertEqual(p.m.cell_n, 11)
                ends = p.ends.clone()
                ends[1, 2] += 0.1
                other = torch.stack((p.ends, ends))
                if kind in (2, 3, 5):
                    with self.assertRaisesRegex(ValueError, f"LD {kind}.*length"):
                        p.geometry(ends=other)
                else:
                    p.geometry(ends=other)
                if kind == 5:
                    with self.assertRaisesRegex(ValueError, "LD 5.*radius"):
                        p.geometry(radii=[0.001, 0.002])
                else:
                    p.geometry(radii=[0.001, 0.002])

    def test_shared_parameter_derivative_matches_explicit_loaded_dipoles(self):
        wire = "CE\nGW 1 11 .1 0 -.25 .1 0 .25 .001\n"
        controls = "GE\nLD 2 0 0 0 1000\nEX 0 2 6 0 1\nXQ\nEN\n"

        def trial(other):
            p = wire_plan(parse_program(wire + other + controls))
            length = torch.tensor(1.1, dtype=torch.float64, requires_grad=True)
            scale = torch.stack((length.new_ones(()), length.new_ones(()), length))
            g = p.geometry(starts=p.starts * scale, ends=p.ends * scale)
            a, _, c = p.solve(g)[-1]
            z = 1 / (a + c)[p.feeds[0]]
            return z, torch.autograd.grad(z.real, length)[0]

        mirror = trial("GX 1 100\n")
        explicit = trial("GW 2 11 -.1 0 -.25 -.1 0 .25 .001\n")
        torch.testing.assert_close(mirror, explicit, rtol=1e-10, atol=1e-10)
        self.assertGreater(abs(mirror[1]), 1.0)

    def test_dimensions_and_domain(self):
        p = plan()
        for keyword, values in [
            ("starts", [p.starts[0], p.starts.T, p.starts[None, :1], p.starts * math.inf]),
            ("ends", [p.starts, torch.stack((p.ends, p.starts)), p.ends * math.nan]),
            ("frequency_hz", [math.nan, math.inf, -1, 0, [], [10e6, 0]]),
            (
                "radii",
                [
                    0.1,
                    [0.001],
                    [0.001, -0.001],
                    [0, 0.001],
                    [math.inf, 0.001],
                    [math.nan, 0.001],
                    p.radius + 1j,
                ],
            ),
        ]:
            for value in values:
                with self.subTest(field=keyword, value=value), self.assertRaises(ValueError):
                    p.geometry(**{keyword: value})
        with self.assertRaisesRegex(ValueError, "batch"):
            p.geometry(radii=p.radius.repeat(3, 1), frequency_hz=[200e6, 240e6])

    def test_existing_joint_must_move_together(self):
        p = plan()
        starts = p.starts.clone()
        starts[1, 2] = 0.04
        with self.assertRaisesRegex(ValueError, "existing junction"):
            p.geometry(starts=starts)
        ends = p.ends.clone()
        ends[0, 2] = 0.04
        changed = p.geometry(starts=starts, ends=ends)
        self.assertAlmostEqual(float(changed.length[0]), 0.07)
        with self.assertRaisesRegex(ValueError, "existing junction"):
            p.geometry(starts=torch.stack((p.starts, starts)), ends=p.ends)

    def test_new_contacts_include_interior_nodes_and_one_way_near_matches(self):
        p = plan(SEPARATE)
        for point in [(0, 0, 0), (0.24, 0, 0), (0.000099, 0, 0)]:
            starts = p.starts.clone()
            starts[1] = p.alg.arr(point)
            with self.subTest(point=point), self.assertRaisesRegex(ValueError, "new wire contact"):
                p.geometry(starts=starts)
        # Crossing the middle of a segment is not a node contact.
        starts[1] = p.alg.arr([0.06, 0.0, 0.0])
        p.geometry(starts=starts)
        # An entirely new intersection of two interior nodes.
        starts[1] = p.alg.arr([0.0, -0.24, 0.0])
        with self.assertRaisesRegex(ValueError, "new wire contact"):
            p.geometry(starts=starts)

    def test_ground_images_are_independent_of_electrical_ground(self):
        p = plan("GW 1 4 0 0 0 0 0 .24 .001", 1, "GN 1\n")
        for z in (1e-12, 0.01, -0.01):
            with self.subTest(z=z), self.assertRaisesRegex(ValueError, "ground"):
                p.geometry(starts=[[0, 0, z]])
        elevated = plan("GW 1 4 0 0 .01 0 0 .24 .001", 1, "GN 1\n")
        for z in (0, 0.00001):
            with self.assertRaisesRegex(ValueError, "ground-image"):
                elevated.geometry(starts=[[0, 0, z]])
        # With GE -1 there is no image connection at z=0.
        ungrounded = plan("GW 1 4 0 0 0 0 0 .24 .001", -1, "GN 1\n")
        ungrounded.geometry(starts=[[0, 0, 0.01]])

    def test_moving_an_open_endpoint_to_ground_matches_the_deck(self):
        wire = "GW 1 7 0 0 .02 0 0 .25 .001"
        contact = wire.replace(".02", "0")
        soil = "GN 0 0 0 0 13 .005\n"
        for ge in (0, -1):
            with self.subTest(ge=ge):
                p = plan(wire, ge, soil)
                with self.assertRaisesRegex(Unsupported, "ground contact"):
                    plan(contact, ge, soil)
                with self.assertRaisesRegex(ValueError, "ground contact"):
                    p.geometry(starts=[[0, 0, 0]])
                with self.assertRaisesRegex(ValueError, "ground contact"):
                    p.geometry(ends=torch.stack((p.ends, torch.zeros_like(p.ends))))
                # Only GE 1 snaps ends within the image tolerance to the plane.
                p.geometry(starts=[[0, 0, 1e-6]])
                perfect = plan(wire, ge, "GN 1\n")
                moved = perfect.geometry(starts=[[0, 0, 0]])
                direct = plan(contact, ge, "GN 1\n")
                torch.testing.assert_close(perfect.solve(moved)[0], direct.solve()[0])
        grounded = plan(contact, 1, soil)
        grounded.geometry(starts=grounded.starts)

    def test_ek_switches_fail_even_if_junctions_stay_closed(self):
        p = plan(setup="EK\n")
        with self.assertRaisesRegex(ValueError, "EK"):
            p.geometry(radii=[[0.001, 0.001], [0.001, 0.003]])
        ends = p.ends.clone()
        ends[1, 0] = 0.01
        with self.assertRaisesRegex(ValueError, "EK"):
            p.geometry(ends=ends)
        p.geometry(radii=p.radius * 1.4)
        unequal = plan(PAIRS.removesuffix(".001") + ".002", setup="EK\n")
        with self.assertRaisesRegex(ValueError, "EK"):
            unequal.geometry(radii=[0.001, 0.001])
        grounded = plan("GW 1 4 0 0 0 0 0 .24 .001", 1, "GN 1\nEK\n")
        with self.assertRaisesRegex(ValueError, "EK"):
            grounded.geometry(ends=[[0.02, 0, 0.24]])

    def test_wire_to_patch_anchor_does_not_move(self):
        one = plan("GW 1 4 0 0 0 0 0 .24 .001")
        p = Plan(replace(one.m, patch_connections=((1, -1, 1),)))
        p.geometry(ends=[[0, 0, 0.20]])
        with self.assertRaisesRegex(ValueError, "wire-to-patch"):
            p.geometry(starts=[[0, 0, 0.01]])

    def test_hz_alias_and_joint_batches_follow_scalar_solves(self):
        p = plan(setup="EK\n")
        frequencies = p.alg.arr([[149.9e6], [299.8e6]])
        scales = p.alg.arr([0.90, 1.05, 1.10])
        with self.assertRaisesRegex(ValueError, "either"):
            p.geometry(1e6, frequency_hz=1e6)
        torch.testing.assert_close(
            p.geometry(frequency=frequencies).wavelength,
            p.geometry(frequency_hz=frequencies).wavelength,
        )
        g = p.geometry(
            frequency_hz=frequencies,
            starts=p.starts * scales[:, None, None],
            ends=p.ends * scales[:, None, None],
            radii=p.radius * scales[:, None],
        )
        currents = p.solve(g, tile=3)[-1][0]
        self.assertEqual(currents.shape, (2, 3, 8))
        for i, f in enumerate(frequencies[:, 0]):
            for j, x in enumerate(scales):
                sub = p.geometry(f, p.starts * x, p.ends * x, p.radius * x)
                torch.testing.assert_close(currents[i, j], p.solve(sub)[-1][0])

    def test_valid_geometry_and_field_gradients_are_preserved(self):
        p = plan(setup="EK\n")

        def power(s):
            g = p.geometry(
                frequency_hz=299.8e6 * s, starts=p.starts * s, ends=p.ends * s, radii=p.radius * s
            )
            et, _ = p.field(g, p.solve(g, tile=3)[-1], [0.68], [0.41])
            return et.abs().square().sum()

        s = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
        (actual,) = torch.autograd.grad(power(s), s)
        h = 1e-6
        expected = (power(1 + h) - power(1 - h)) / (2 * h)
        self.assertTrue(torch.isfinite(actual) and abs(actual) > 1e-8)
        torch.testing.assert_close(actual, expected, rtol=1e-5, atol=1e-8)

    def test_default_deck_path_skips_node_reconstruction(self):
        path = Path(__file__).resolve().parents[1] / "compatibility/models/free/funet-tonna.nec"
        p = Plan(parse_program(path.read_bytes()).executions[0].model)
        basic = p.geometry()
        self.assertNotIn("_nodes", vars(p))
        check = p.geometry(starts=p.starts, ends=p.ends, radii=p.radius)
        torch.testing.assert_close(check.center, basic.center)
