"""Regression checks for geometry gradients on a fixed-mesh Yagi."""

import math
import unittest

import numpy as np
import torch

from antsolve import Unsupported, parse_program
from antsolve.compat import execute, simulate, wire_plan
from antsolve.kernels import NEC2, somnec
from antsolve.kernels.near import charge
from tests.fixtures.wires import GROUND_WIRE as SOIL

WIRE = "CE Centre-fed dipole\nGW 1 11 0 0 -.24 0 0 .24 .001\nGE\n"
DRIVE = "EX 0 1 6 0 1\n"


class ParsedWirePlan(unittest.TestCase):
    def check_currents(self, program, index=None, table=None):
        plan = wire_plan(program, index=index, ground_table=table)
        act = tuple(execute(program, ground_table=table))[index or 0]
        *_, (a, _, c) = plan.solve()
        np.testing.assert_allclose((a + c).numpy(), act.solution.currents, rtol=3e-10, atol=1e-13)
        self.assertEqual(plan.kh, act.execution.kh)
        self.assertEqual(plan.feeds, [i - 1 for _, i in act.execution.feeds])

    def test_preserves_matrix_controls_loads_and_voltage(self):
        for cards in ("", "KH 0 0 0 0 .05\n", "LD 4 1 3 3 3 4\nEK\n"):
            with self.subTest(cards=cards):
                program = parse_program(WIRE + cards + DRIVE + "XQ\nEN\n")
                self.check_currents(program)

    def test_scalar_and_feed_only_overrides_cannot_drive_or_load_all_segments(self):
        plan = wire_plan(parse_program(WIRE + DRIVE + "XQ\nEN\n"))
        g = plan.geometry()
        (feed,) = plan.feeds
        self.assertEqual(plan.rhs(g).count_nonzero(), 1)
        self.assertNotEqual(plan.rhs(g)[feed], 0)
        for key in ("voltage", "loads"):
            for value in (
                1 + 0j,
                plan.voltage[plan.feeds],
                plan.voltage[:, None],
                plan.voltage * float("nan"),
                plan.voltage * float("inf"),
                plan.voltage.expand(0, -1),
            ):
                with (
                    self.subTest(key=key, shape=np.shape(value)),
                    self.assertRaisesRegex(ValueError, key),
                ):
                    plan.solve(**{key: value})
            batch = plan.geometry(frequency_hz=[290e6, 300e6])
            with self.assertRaisesRegex(ValueError, "batch"):
                plan.solve(batch, **{key: plan.voltage.repeat(3, 1)})
        with self.assertRaisesRegex(ValueError, "batch"):
            plan.solve(voltage=plan.voltage.repeat(2, 1), loads=plan.voltage.repeat(3, 1))

    def test_current_projection_needs_full_segment_vectors(self):
        plan = wire_plan(parse_program(WIRE + DRIVE + "XQ\nEN\n"))
        g = plan.geometry()
        _, _, weights, abc = plan.solve(g)
        with self.assertRaisesRegex(ValueError, "one value per segment"):
            plan.currents(g, plan.basis(g), weights[plan.feeds])
        for bad in (
            tuple(v[plan.feeds] for v in abc),
            (abc[0], abc[1][:1], abc[2]),
            abc[:2],
        ):
            with self.assertRaisesRegex(ValueError, "segment"):
                plan.field(g, bad, 1.0, 0.0)
            with self.assertRaisesRegex(ValueError, "segment"):
                charge(g, bad, plan.m.f * 1e6)

    def test_batched_drive_and_load_overrides_keep_gradients_and_segment_order(self):
        plan = wire_plan(parse_program(WIRE + DRIVE + "XQ\nEN\n"))
        (feed,) = plan.feeds
        gains = torch.tensor([1, 2 + 1j], dtype=torch.complex128, requires_grad=True)
        ohms = torch.tensor([0, 20, 50], dtype=torch.float64, requires_grad=True)
        drives = gains[:, None, None] * plan.voltage
        loads = ohms[:, None] * (plan.idx == feed)
        matrix, rhs, _, (a, _, c) = plan.solve(voltage=drives, loads=loads, tile=4)
        self.assertEqual(matrix.shape, (3, plan.n, plan.n))
        self.assertEqual(rhs.count_nonzero(), 2)
        currents = a + c
        self.assertEqual(currents.shape, (2, 3, plan.n))
        for i, gain in enumerate(gains):
            for j, value in enumerate(ohms):
                event = WIRE + f"LD 4 1 6 6 {value.item()}\n" + DRIVE + "XQ\nEN\n"
                (result,) = execute(parse_program(event))
                expected = torch.tensor(result.solution.currents) * gain
                torch.testing.assert_close(currents[i, j], expected, rtol=3e-10, atol=1e-13)
        power = currents[..., feed].abs().square().sum()
        dg, dz = torch.autograd.grad(power, (gains, ohms))
        for gradient in (dg, dz):
            self.assertTrue(torch.isfinite(gradient).all())
            self.assertTrue((gradient.abs() > 0).all())

    def test_selects_a_sweep_step_and_validates_the_live_grid(self):
        program = parse_program(SOIL.replace("FR 0 1 0 0 7.15", "FR 0 2 0 0 7.15 .001") + "EN\n")
        with self.assertRaisesRegex(ValueError, "index"):
            wire_plan(program)
        for invalid in (-1, 2, False, 0.5):
            with self.assertRaises(IndexError):
                wire_plan(program, index=invalid)
        self.check_currents(program, 1, somnec.generate(13, 0.005, 7.15))
        with self.assertRaisesRegex(Unsupported, "matching SOMNEC"):
            wire_plan(program, index=1, ground_table=somnec.generate(12, 0.005, 7.15))

    def test_rejects_silent_substitutions(self):
        with self.assertRaisesRegex(ValueError, "no calculations"):
            wire_plan(parse_program(WIRE + "EN\n"))
        with self.assertRaises(TypeError):
            wire_plan(parse_program(WIRE + "EN\n").structures[0])
        for lines in (
            DRIVE + "NT 1 6 1 7 .02 0 -.02 0 .02\nXQ",
            DRIVE + "TL 1 6 1 7 300 .05\nXQ",
            "EX 5 1 6 0 1\nXQ",
            "EX 1 1 1 0 45 45 0\nXQ",
            "WG",
            "WG\nNX\nCE Continued\nGF\nGE\n" + DRIVE + "XQ",
        ):
            with self.subTest(lines=lines):
                program = parse_program(WIRE + lines + "\nEN\n")
                with self.assertRaises(Unsupported):
                    wire_plan(program, index=len(program.executions) - 1)
        mixed = WIRE.replace("GE\n", "SP 0 0 .3 0 0 90 0 .01\nGE\n")
        with self.assertRaisesRegex(Unsupported, "surfaces"):
            wire_plan(parse_program(mixed + DRIVE + "XQ\nEN\n"))


# Same five lengths/gaps in metres as the earlier design study. Keep the
# topology and excitation fixed. No approximate quadrature or KH override.
INITIAL = (0.52, 0.49, 0.45, 0.2, 0.2)
TUNED = (0.478581856598, 0.456373981120, 0.449929927198, 0.283082433096, 0.249243558251)


def deck(q):
    lengths, gaps = q[:3], q[3:]
    wires = ["CE"]
    for tag, (length, x) in enumerate(zip(lengths, (0.0, gaps[0], sum(gaps)), strict=True), 1):
        wires.append(f"GW {tag} 21 {x:.12g} 0 {-length / 2:.12g} {x:.12g} 0 {length / 2:.12g} .001")
    wires += ["GE", "FR 0 1 0 0 299.792458", "EX 0 2 11 0 1", "RP 0 1 1 0 90 0", "EN"]
    return "\n".join(wires) + "\n"


def from_deck(q):
    (result,) = simulate(deck(q)).results
    (z,) = result.impedances
    gain = result.observations[0].pattern.total_db[0]
    return gain + 10 * math.log10(1 - abs((z - 50) / (z + 50)) ** 2)


def from_tensors(plan, q):
    lengths, gaps = q[:3], q[3:]
    x = torch.stack((q.new_zeros(()), gaps[0], gaps.sum()))
    starts = torch.stack((x, torch.zeros_like(x), -lengths / 2), -1)
    ends = torch.stack((x, torch.zeros_like(x), lengths / 2), -1)
    g = plan.geometry(starts=starts, ends=ends)
    _, _, _, abc = plan.solve(g)
    current = (abc[0] + abc[2])[plan.feeds[0]]
    z = 1 / current
    et, ep = plan.field(g, abc, q.new_tensor([90 * NEC2.radians_per_degree]), q.new_zeros(1))
    gain = NEC2.two_pi * (et.abs() ** 2 + ep.abs() ** 2) / (NEC2.eta * 0.5 * current.real)
    return 10 * torch.log10(gain[0] * (1 - abs((z - 50) / (z + 50)) ** 2))


def check_gradients():
    plan = wire_plan(parse_program(deck(INITIAL)))
    q = torch.tensor(INITIAL, dtype=torch.float64, requires_grad=True)
    value = from_tensors(plan, q)
    (grad,) = torch.autograd.grad(value, q)
    # Reparse each perturbed deck and use the ordinary API including LU,
    # observations and power. Keep the independently printed decimal fields
    # out of finite differences so the check probes the unrounded solve.
    estimates = []
    for step in (1e-5, 3e-6):
        estimates.append(
            [
                (from_deck(INITIAL + dx) - from_deck(INITIAL - dx)) / (2 * step)
                for dx in step * np.eye(len(INITIAL))
            ]
        )
    return value.item(), grad.numpy(), np.array(estimates)


class FixedTopologyTests(unittest.TestCase):
    def test_five_geometry_derivatives(self):
        value, gradient, estimates = check_gradients()
        self.assertAlmostEqual(value, from_deck(INITIAL), places=9)
        for estimate in estimates:
            np.testing.assert_allclose(gradient, estimate, rtol=2e-4, atol=2e-4)

    def test_earlier_yagi_improves_with_legacy_defaults(self):
        # PyNEC baselines in benchmarks/results/optimization.csv. The
        # historical constants can move the objectives by a few mdB.
        self.assertAlmostEqual(from_deck(INITIAL), 6.9541, delta=0.01)
        self.assertAlmostEqual(from_deck(TUNED), 9.0321, delta=0.01)
