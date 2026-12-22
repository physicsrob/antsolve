"""Two-port tests against the recovered January 1981 Fortran listing."""

import math
import unittest
from dataclasses import replace
from pathlib import Path

import torch

from antsolve.backend import execute
from antsolve.kernels import Plan
from antsolve.networks import Circuit, Network, solve_network
from antsolve.program import parse_program

BASE = Path(__file__).resolve().parents[1] / "benchmarks/networks"


def fixture(name="direct", style="fixed"):
    data = (BASE / style / (name + ".nec")).read_bytes()
    dialect = "fixed-bz" if style == "fixed" else style
    (task,) = parse_program(data, dialect=dialect).executions
    return task.model, task.networks


def prepare(model):
    p = Plan(model)
    g = p.geometry()
    basis = p.basis(g)
    return p, g, basis, p.assemble(g, basis)


class TerminalCircuit(unittest.TestCase):
    """The circuit sees only original terminal voltages and work currents."""

    def setUp(self):
        model, _ = fixture()
        plan = Plan(model)
        # A one-siemens branch between the feed and the floating terminal.
        card = Network("NT", 32, 11, (1, 0, -1, 0, 1, 0))
        self.drive = torch.tensor([2j], dtype=torch.complex128, requires_grad=True)
        self.circuit = Circuit((card,), (11,), plan.geometry(), self.drive, plan.profile.two_pi)

    def test_nonsymmetric_antenna_and_gradients(self):
        # No averaging of the two measured mutual admittances. The floating
        # row gives V2 = (1 - .25) V1 / (2 + 1). NETWK reports it first.
        y = self.drive.new_tensor([[2, 0.5], [0.25, 2]])
        voltage, diagnostic, pivots = self.circuit.voltages(y, asymmetry=True)
        self.assertEqual(self.circuit.segments, (11, 32))
        self.assertEqual(self.circuit.terminal_segments, (32, 11))
        self.assertEqual((diagnostic.first, diagnostic.second, diagnostic.maximum), (11, 32, 0.5))
        self.assertFalse(pivots)
        result = self.circuit.measure(voltage, y @ voltage)
        self.assertEqual(result.terminal_voltage.tolist(), [0.5j, 2j])
        self.assertEqual(result.terminal_current.tolist(), [1.5j, 4.25j])
        self.assertEqual(result.source_current.item(), 5.75j)
        self.assertEqual(result.network_loss.item(), 1.125)
        self.assertEqual(result.kcl_error.item(), 0)
        (slope,) = torch.autograd.grad(result.network_loss, self.drive)
        self.assertEqual(slope.item(), 1.125j)

    def test_checks_the_combined_solution_and_rejects_broadcasting(self):
        y = self.drive.new_tensor([[2, 0.5], [0.25, 2]])
        with self.assertRaisesRegex(ValueError, "admittance"):
            self.circuit.voltages(y[:1])
        with self.assertRaisesRegex(ArithmeticError, "nonfinite"):
            self.circuit.voltages(y * float("nan"))
        v, _, _ = self.circuit.voltages(y)
        with self.assertRaisesRegex(ValueError, "per antenna port"):
            self.circuit.measure(v, y[:1] @ v)
        # A mistaken projection after solving the floating equation must
        # fail even though the admittance alone is self-consistent.
        with self.assertRaisesRegex(ArithmeticError, "residual"):
            self.circuit.measure(v, y.T @ v)

    def test_driven_ports_must_be_present_and_finite_even_without_a_floating_row(self):
        model, cards = fixture()
        plan = Plan(model)
        geometry = plan.geometry()
        for invalid in (0, model.n + 1):
            with self.assertRaisesRegex(ValueError, "Source segment"):
                Circuit(cards, (invalid,), geometry, self.drive, plan.profile.two_pi)
        with self.assertRaisesRegex(ValueError, "complex drive"):
            Circuit(cards, (11,), geometry, self.drive.real, plan.profile.two_pi)
        drive = self.drive.new_ones(2)
        circuit = Circuit(cards, (11, 32), geometry, drive, plan.profile.two_pi)
        with self.assertRaisesRegex(ArithmeticError, "nonfinite terminal current"):
            circuit.measure(drive, drive.new_tensor([float("inf"), 1]))


# From the printed build on benchmarks/networks/fixed. Input impedance,
# first connection voltage/current, network loss and the nonzero field
# component (magnitude and phase, degrees) at theta=60, phi=0.
REFERENCE = {
    "above_soil": (
        70.5125 - 1.14052j,
        0.401236 + 0.0262653j,
        0.00365902 + 0.00337605j,
        0.0032811,
        0.228488,
        135.90,
    ),
    "admittance": (
        69.9078 + 2.32150j,
        0.388337 + 0.0367511j,
        0.00389686 + 0.00324697j,
        0.0033339,
        0.264922,
        88.36,
    ),
    "crossed": (
        89.6858 - 38.4842j,
        -1.05589 + 0.345796j,
        -0.00224736 + 0.0141671j,
        0.0,
        0.710848,
        -59.10,
    ),
    "direct": (
        16.2563 - 16.2436j,
        1.69112 - 0.853777j,
        0.00554878 - 0.0100387j,
        0.0,
        1.27455,
        89.62,
    ),
    "manual5": (
        42.3251 - 0.448449j,
        -0.676615 + 0.727105j,
        -0.000187444 - 0.00190087j,
        0.0010504,
        1.97023,
        -39.77,
    ),
    "shunts": (
        46.9181 - 1.30691j,
        0.0883750 - 0.745074j,
        -0.00275961 + 0.000764523j,
        0.0061295,
        0.656126,
        36.27,
    ),
}


class NetworkAdapter(unittest.TestCase):
    def test_printed_reference(self):
        for name, (z, v, i, loss, magnitude, phase) in REFERENCE.items():
            for style in ("fixed", "free"):
                with self.subTest(name=name, style=style):
                    model, cards = fixture(name, style)
                    p, g, b, m = prepare(model)
                    result = solve_network(p, g, b, m, cards)
                    self.assertEqual(result.wire_current.dtype, torch.complex128)
                    self.assertAlmostEqual(1 / result.source_current[0].item(), z, delta=1e-4)
                    self.assertAlmostEqual(result.terminal_voltage[0].item(), v, delta=6e-6)
                    self.assertAlmostEqual(result.terminal_current[0].item(), i, delta=6e-8)
                    self.assertAlmostEqual(result.network_loss.item(), loss, delta=6e-8)
                    self.assertLess(result.kcl_error, 1e-12)
                    self.assertAlmostEqual(
                        result.accepted_power.item(),
                        (result.terminal_power.sum() + result.network_loss).item(),
                        places=13,
                    )
                    if name == "manual5":
                        order = (8, 13, 18, 23, 29, 36, 43, 50, 57, 65, 74, 3)
                        self.assertGreater(
                            abs(result.source_current[0]), 8 * abs(result.wire_current[2])
                        )
                    else:
                        order = (32, 11)
                    self.assertEqual(result.terminal_segments, order)
                    torch.testing.assert_close(
                        result.terminal_current, result.wire_current[[s - 1 for s in order]]
                    )
                    theta = g.wavelength.new_tensor([60 * p.profile.radians_per_degree])
                    et, ep = p.field(g, result.abc, theta, torch.zeros_like(theta))
                    field = ep if name == "manual5" else et
                    self.assertAlmostEqual(field.abs().item(), magnitude, delta=6e-6)
                    self.assertAlmostEqual(math.degrees(field.angle().item()), phase, delta=0.006)

    def test_implicit_length_frequency_sweep(self):
        # The printed reference used FR 0 3 0 0 225. 50. and a single RP direction.
        data = (
            (BASE / "free/direct.nec")
            .read_text()
            .replace("FR 0 1 0 0 299.792458 0.0", "FR 0 3 0 0 225. 50.")
        )
        values = [3.29647 - 19.3629j, 24.6218 - 24.5859j, 11.5100 - 15.5567j]
        for task, z in zip(parse_program(data).executions, values, strict=True):
            with self.subTest(mhz=task.model.f):
                (card,) = task.networks
                args = prepare(task.model)
                result = solve_network(*args, task.networks)
                self.assertAlmostEqual(1 / result.source_current[0].item(), z, delta=1e-4)
                (line,) = result.networks
                self.assertEqual(line.line_type, "STRAIGHT")
                self.assertAlmostEqual(line.display_values[1], 0.2)
                for length in (0.2, -1.0):
                    other = replace(card, values=(50.0, length, 0.0, 0.0, 0.0, 0.0))
                    explicit = solve_network(*args, [other])
                    torch.testing.assert_close(result.source_current, explicit.source_current)
        self.assertEqual(card.values[1], 0.0)

    def test_mixed_networks_and_two_sources(self):
        model, (line,) = fixture()
        model = replace(model, sources=((2, 10, 0.7j), (1, 11, 1.0)))
        nt = Network("NT", 31, 8, (0.012, 0.006, -0.01, -0.005, 0.016, 0.003))
        tl = Network("TL", 32, 25, (-75.0, 0.226, 0.0, 0.0, 0.01, 0.002))
        s = solve_network(*prepare(model), [line, nt, tl])
        self.assertEqual(s.terminal_segments, (32, 8, 25, 11, 31))
        self.assertEqual(s.networks[1:], (tl, nt))
        self.assertEqual(tl.line_type, "CROSSED")
        self.assertEqual(tl.display_values[0], 75.0)
        self.assertEqual(nt.display_values, nt.values)
        self.assertIsNone(nt.line_type)
        self.assertAlmostEqual(s.source_current[0].item(), 0.00607481 + 0.00386531j, delta=6e-8)
        self.assertAlmostEqual(s.source_current[1].item(), 0.0271019 + 0.00200943j, delta=6e-8)
        self.assertAlmostEqual(s.accepted_power.item(), 0.014904, delta=6e-7)
        self.assertAlmostEqual(s.network_loss.item(), 0.011067, delta=6e-7)
        self.assertLess(s.kcl_error, 1e-12)
        self.assertLess(s.terminal_power[1], 0)

    def test_all_or_no_terminals_driven(self):
        model, cards = fixture()
        both = replace(model, sources=((2, 11, 0.3 + 0.4j), (1, 11, 1.0)))
        s = solve_network(*prepare(both), cards)
        self.assertEqual(s.terminal_segments, (11, 32))
        self.assertAlmostEqual(s.source_current[0].item(), 0.00831060 + 0.0249282j, delta=6e-8)
        self.assertAlmostEqual(s.source_current[1].item(), -0.00455594 - 0.00430379j, delta=6e-8)
        self.assertEqual(s.kcl_error.item(), 0.0)
        neither = replace(model, sources=((1, 5, 0.9 + 0.4j),))
        s = solve_network(*prepare(neither), cards)
        self.assertEqual(s.terminal_segments, (11, 32))
        self.assertAlmostEqual(s.source_current[0].item(), 0.00183894 + 0.000698289j, delta=6e-9)
        self.assertEqual(s.source_current[0], s.wire_current[4])
        self.assertAlmostEqual(s.terminal_power.sum().item(), 0.0, places=13)

    def test_replacement_and_cancellation(self):
        prefix = (BASE / "free/direct.nec").read_text().partition("RP ")[0]
        program = parse_program(prefix + "XQ\nTL 0 11 0 32 -50. 0.\nXQ\nNT 0 -1 0 0\nXQ\nEN\n")
        direct, crossed, bare = execute(program)
        self.assertEqual([e.matrix_setup for e in program.executions], [True, False, False])
        self.assertAlmostEqual(direct.impedances[0], REFERENCE["direct"][0], delta=1e-4)
        self.assertAlmostEqual(crossed.impedances[0], REFERENCE["crossed"][0], delta=1e-4)
        self.assertAlmostEqual(bare.impedances[0], 78.0154 + 88.3585j, delta=1e-4)
        self.assertEqual(bare.solution.networks, ())
        self.assertEqual(bare.solution.terminals, ())

    def test_load_at_floating_terminal(self):
        model, cards = fixture("shunts")
        model = replace(model, loads=((4, 2, 11, 11, 15.0, 2.0, 0.0),))
        s = solve_network(*prepare(model), cards)
        self.assertAlmostEqual(1 / s.source_current.item(), 47.1478 - 1.41112j, delta=1e-4)
        self.assertAlmostEqual(s.network_loss.item(), 0.0059829, delta=6e-8)
        self.assertLess(s.kcl_error, 1e-12)

    def test_reuse_wire_factors(self):
        model, cards = fixture("manual5")
        args = prepare(model)
        factors = torch.linalg.lu_factor(args[-1])
        for shunt in (0.02, 0.01):
            last = replace(cards[-1], values=(*cards[-1].values[:4], shunt, 0.0))
            edited = (*cards[:-1], last)
            expected = solve_network(*args, edited)
            reused = solve_network(*args, edited, factors=factors)
            torch.testing.assert_close(reused.source_current, expected.source_current)
            torch.testing.assert_close(reused.abc, expected.abc)

    def test_invalid_and_singular_networks(self):
        model, (card,) = fixture()
        args = prepare(model)
        for change in (
            dict(kind="XX"),
            dict(first=0),
            dict(second=11),
            dict(second=43),
            dict(values=(50.0,)),
            dict(values=(0.0,) * 6),
            dict(values=(math.nan,) * 6),
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve_network(*args, [replace(card, **change)])
        half_wave = args[1].wavelength.item() / 2
        line = replace(card, values=(50.0, half_wave, 0.0, 0.0, 0.0, 0.0))
        with self.assertRaisesRegex(ArithmeticError, "Half-wave"):
            solve_network(*args, [line])

        # Cancel the entire driving-point admittance at the floating port.
        p, g, b, m = args
        unit = torch.zeros_like(p.voltage)
        unit[31] = 1
        a, _, c = p.currents(g, b, torch.linalg.solve(m, p.rhs(g, unit)))
        y = -(a[31] + c[31]).item()
        cancellation = Network("NT", 11, 32, (0.0, 0.0, 0.0, 0.0, y.real, y.imag))
        with self.assertRaisesRegex(ArithmeticError, "conditioned"):
            solve_network(*args, [cancellation])
