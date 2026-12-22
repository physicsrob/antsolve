"""Check ideal networks and CP independently of wire-center samples."""

import unittest
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import NEC2, Galerkin
from antsolve.coupling import compute
from antsolve.solvers.problem import Conditions, Sampling, Series, Voltage, Wires
from tests.test_coupling_reference import probes
from tests.test_network_pivots import _decks

BASE = Path(__file__).resolve().parents[1] / "benchmarks/networks"
DIPOLES = """CE two unequal parallel dipoles
GW 1 11 0 0 -.25 0 0 .25 .001
GW 2 11 .22 0 -.23 .22 0 .23 .001
GE 0
FR 0 1 0 0 299.8
LD 0 2 6 6 14 5e-9
"""
# The 2nd feed is also a network endpoint. Three terminals float.
MIXED = DIPOLES + """TL 1 6 2 6 50 0
NT 2 6 1 3 .012 .006 -.010 -.005 .016 .003
TL 2 6 2 3 -75 .13 .001 .002 .020 -.003
EX 0 2 9 0 .25 .7
EX 0 1 6 10 .8 -.3
RP 0 3 2 0 20 15 30 45
NE 0 1 1 1 .07 .04 .08
NH 0 1 1 1 .07 .04 .08
EN
"""
PORTS = (20, 6, 17, 3, 14)
SPLITS = {20: 2, 6: 2, 17: 3, 3: 4}
PARTS = tuple(SPLITS.get(i, 1) for i in range(1, 23))


def _antenna(solver, ports, parts):
    """Directly drive every child interval. Measure its current separately."""
    points = ((0, 0, -0.25), (0, 0, 0.25), (0.22, 0, -0.23), (0.22, 0, 0.23))
    wires = Wires(
        tuple(torch.tensor(points, dtype=torch.float64)),
        ((0, 1), (2, 3)),
        (torch.tensor(0.001, dtype=torch.float64),) * 2,
    )
    sampling = Sampling.from_counts((11, 11), parts)
    load = Series(1, 14, 5e-9, 0, Fraction(5, 11), Fraction(6, 11))
    system = solver.prepare(wires, sampling, 299.8e6, conditions=Conditions(loads=(load,)))
    pieces = []
    weights = np.zeros((sum(parts[i - 1] for i in ports), len(ports)))
    for col, number in enumerate(ports):
        leg, index = divmod(number - 1, 11)
        n = parts[number - 1]
        for j in range(index * n, (index + 1) * n):
            weights[len(pieces), col] = 1 / n
            pieces.append((leg, Fraction(j, 11 * n), Fraction(j + 1, 11 * n)))

    def drive(v):
        return system.excite(
            tuple(
                Voltage(leg, complex(u), a, b)
                for (leg, a, b), u in zip(pieces, weights @ v, strict=True)
            )
        )

    y = np.column_stack([weights.T @ drive(v).port_currents_a.numpy() for v in np.eye(len(ports))])
    return y, drive


def _circuit():
    """Explicit two-port stamps for the three cards in MIXED, wavelength one metre."""
    y = np.zeros((5, 5), dtype=complex)
    y[2:4, 2:4] = [[0.012 + 0.006j, -0.010 - 0.005j], [-0.010 - 0.005j, 0.016 + 0.003j]]
    y[2, 2] += 0.001 + 0.002j
    y[4, 4] += 0.020 - 0.003j
    for a, b, length, z in ((1, 2, 0.22, 50), (2, 4, 0.13, -75)):
        phase = 6.283185308 * length
        y[a, a] -= 1j / (abs(z) * np.tan(phase))
        y[b, b] -= 1j / (abs(z) * np.tan(phase))
        y[a, b] += 1j / (z * np.sin(phase))
        y[b, a] += 1j / (z * np.sin(phase))
    return y


class Circuits(unittest.TestCase):
    def test_shared_collocation_matches_historical_output(self):
        for dialect, style in (("free", "free"), ("fixed-bz", "fixed")):
            cases = {p.stem: p.read_bytes() for p in (BASE / style).glob("*.nec")}
            cases.update({f"pivot-{name}": data for name, data in _decks().items()})
            cases.update({f"cp-{name}": data for name, data, *_ in probes(style == "fixed")})
            for name, data in cases.items():
                with self.subTest(dialect=dialect, name=name):
                    expected = antsolve.compat.simulate(data, dialect=dialect)
                    with (
                        patch("antsolve.backend.execute", side_effect=AssertionError),
                        patch("antsolve.backend.solve_network", side_effect=AssertionError),
                    ):
                        got = _SharedNEC2().simulate(data, dialect=dialect)
                    self.assertEqual(_untimed(got.listing), _untimed(expected.listing))
                    for a, b in zip(got.results, expected.results, strict=True):
                        self.assertEqual(a.coupling, b.coupling)
                        self.assertEqual(a.solution.networks, b.solution.networks)
                        self.assertEqual(a.solution.terminals, b.solution.terminals)
                        self.assertEqual(a.solution.network_pivots, b.solution.network_pivots)
                        self.assertEqual(a.solution.asymmetry, b.solution.asymmetry)

    def test_mixed_two_ports_and_separate_load_on_unequal_cuts(self):
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):
                y, drive = _antenna(solver, PORTS, PARTS)
                circuit = _circuit()
                total = y + circuit
                applied = np.array([0.25 + 0.7j, 0.8 - 0.3j])
                floating = np.linalg.solve(total[2:, 2:], -total[2:, :2] @ applied)
                v = np.r_[applied, floating]
                expected = drive(v)
                wire_current = y @ v
                external = total @ v
                load_w = 7 * abs(wire_current[2]) ** 2
                circuit_w = np.vdot(v, circuit @ v).real / 2
                accepted = np.vdot(applied, external[:2]).real / 2
                run = solver.simulate(MIXED, subdivisions=PARTS)
                a, e, h = run.results
                s = a.solution
                self.assertIs(s, e.solution)
                self.assertIs(s, h.solution)
                self.assertEqual([p.segment for p in s.ports], [20, 6])
                self.assertEqual([p.segment for p in s.terminals], [17, 3, 14, 6])
                self.assertEqual([p.tag for p in s.terminals], [2, 1, 2, 1])
                self.assertEqual([c.line_type for c in s.networks], ["STRAIGHT", "CROSSED", None])
                self.assertAlmostEqual(s.networks[0].display_values[1], 0.22)
                self.assertLess(s.kcl_error, 1e-11)
                for x, ref in (
                    ([p.current for p in s.ports], external[:2]),
                    ([p.voltage for p in s.terminals], v[[2, 3, 4, 1]]),
                    ([p.current for p in s.terminals], wire_current[[2, 3, 4, 1]]),
                    ([s.accepted, s.loss, s.network_loss], [accepted, load_w, circuit_w]),
                    (s.currents, expected.segment_currents_a),
                    (s.charge, expected.line_charge_c_per_m),
                ):
                    np.testing.assert_allclose(x, ref, rtol=1e-8, atol=1e-21)
                self.assertAlmostEqual(
                    s.accepted,
                    s.ports[0].power + sum(p.power for p in s.terminals) + s.network_loss,
                    places=13,
                )
                # A center-sample circuit would measurably misstate dissipation.
                self.assertGreater(abs(7 * abs(s.currents[16]) ** 2 - s.loss), 1e-7)
                # The diagnostic observes the bare wire admittance in card order.
                order = [1, 2, 3, 4, 0]
                errors = [
                    abs((y[i, j] - y[j, i]) / y[i, j])
                    for k, i in enumerate(order)
                    for j in order[:k]
                ]
                self.assertAlmostEqual(s.asymmetry.maximum, max(errors), delta=1e-10)
                self.assertAlmostEqual(
                    s.asymmetry.rms, np.linalg.norm(errors) / np.sqrt(10), delta=1e-10
                )
                for result, kind in ((a, "RP"), (e, "E"), (h, "H")):
                    (obs,) = result.observations
                    if kind == "RP":
                        angles = torch.from_numpy(obs.points.T.copy()) * 0.01745329252
                        ref = np.column_stack(expected.far_field(*angles))
                    else:
                        ref = expected.near_field(obs.points.copy(), kind)
                    np.testing.assert_allclose(obs.values, ref, rtol=1e-8, atol=1e-12)

    def test_cp_uses_work_currents_after_a_reused_observation(self):
        data = DIPOLES + """CP 0 17 1 6
EX 0 1 3 0 1
XQ
EX 0 2 6 0 1 .25
XQ
NE 0 1 1 1 .04 .03 .05
EX 0 1 6 0 -.4 .75
XQ
EN
"""
        for solver, cuts in ((NEC2(), PARTS), (Galerkin(), PARTS), (Galerkin(), (1,) * 22)):
            with self.subTest(method=solver.name, cuts=cuts):
                y, _ = _antenna(solver, (17, 6), cuts)
                skipped, first, reused, last = solver.simulate(data, subdivisions=cuts).results
                self.assertIs(first.solution, reused.solution)
                self.assertFalse(skipped.coupling or first.coupling or reused.coupling)
                targets = ((0, 17, 17), (1, 6, 6))
                (expected,) = compute(targets, y.T)
                (actual,) = last.coupling
                self.assertEqual((actual.first, actual.second), targets)
                for field in ("load_impedance", "input_impedance", "db", "coefficient"):
                    np.testing.assert_allclose(
                        getattr(actual, field), getattr(expected, field), rtol=1e-9
                    )
                rows = [
                    r.solution.currents[[16, 5]] / r.solution.ports[0].voltage
                    for r in (first, last)
                ]
                (wrong,) = compute(targets, rows)
                self.assertGreater(abs(actual.input_impedance - wrong.input_impedance), 0.01)

    def test_cp_compares_effective_controls_across_checkpoint_drives(self):
        # The GF cards start with default EK/KH even though the saved operator
        # uses EK and KH=.15. Restating either setting leaves that operator intact.
        controls = "EK\nKH 0 0 0 0 .15\n"
        first = "CE\nGF\nGE\nCP 1 6 2 6\nEX 0 1 6 0 1\nXQ\n"
        last = "EX 0 2 6 0 1\nXQ\nEN\n"
        for solver, cuts in ((Galerkin(), 1), (NEC2(), 2)):
            write = solver.simulate(DIPOLES + controls + "WG\nEN\n", subdivisions=cuts)
            options = dict(green=write.saves[0].file, subdivisions=cuts)
            (expected,) = solver.simulate(first + last, **options).results[-1].coupling
            for same in ("EK\n", "KH 0 0 0 0 .15\n"):
                with self.subTest(solver=solver.name, control=same):
                    run = solver.simulate(first + same + last, **options)
                    self.assertEqual(run.results[-1].coupling, (expected,))
            for change in ("EK -1\n", "KH 0 0 0 0 1\n"):
                with self.subTest(solver=solver.name, control=change):
                    with self.assertRaisesRegex(antsolve.Unsupported, "structure changed"):
                        solver.simulate(first + change + last, **options)

    def test_cp_native_restart_only_applies_controls_to_extensions(self):
        writer = DIPOLES + "WG\nNX\nCE\nGF\n"
        first = "GE\nCP 1 6 2 6\nEX 0 1 6 0 1\nXQ\n"
        last = "EX 0 2 6 0 1\nXQ\nEN\n"
        change = "EK\nKH 0 0 0 0 .15\n"
        extra = "GW 3 3 .5 0 -.1 .5 0 .1 .001\n"
        for solver in (NEC2(), _SharedNEC2()):
            with self.subTest(solver=solver):
                expected = solver.simulate(writer + first + last).results[-1]
                actual = solver.simulate(writer + first + change + last).results[-1]
                self.assertEqual(actual.coupling, expected.coupling)
                with self.assertRaisesRegex(antsolve.Unsupported, "structure changed"):
                    solver.simulate(writer + extra + first + change + last)

    def test_cp_distinguishes_explicit_kh_from_an_unlimited_default(self):
        first = DIPOLES + "CP 1 6 2 6\nEX 0 1 6 0 1\nXQ\n"
        last = "EX 0 2 6 0 1\nXQ\nEN\n"
        explicit = first + "KH 0 0 0 0 1\n" + last
        with self.assertRaisesRegex(antsolve.Unsupported, "structure changed"):
            Galerkin().simulate(explicit)
        for cuts in (1, 2):
            with self.subTest(cuts=cuts):
                # NEC-2 already uses one wavelength in the absence of a KH card.
                expected = NEC2().simulate(first + last, subdivisions=cuts).results[-1]
                actual = NEC2().simulate(explicit, subdivisions=cuts).results[-1]
                self.assertEqual(actual.coupling, expected.coupling)

    def test_network_changes_do_not_require_new_antenna_factors(self):
        data = DIPOLES + """TL 1 6 2 6 50 0
EX 0 2 6 0 -.3 .7
EX 0 1 6 10 .6 -.8
XQ
RP 0 1 1 0 55 15
TL 1 6 2 6 -50 0
XQ
NT 0 -1
EX 0 2 6 0 -.3 .7
EX 0 1 6 0 .6 -.8
XQ
EN
"""
        for solver in (NEC2(), Galerkin()):
            with (
                self.subTest(method=solver.name),
                patch.object(type(solver), "prepare", wraps=solver.prepare) as builds,
                torch.device("meta"),
            ):
                a, reused, b, bare = solver.simulate(data, subdivisions=PARTS).results
                self.assertIs(a.solution, reused.solution)
                self.assertEqual(builds.call_count, 1)
                self.assertEqual(bare.solution.terminals, ())
                self.assertIsNone(bare.solution.asymmetry)
                # Both terminals are voltage-driven. Swapping the polarity of
                # the ideal line changes only its own contribution at the feeds.
                for case, sign in ((a, 1), (b, -1)):
                    s = case.solution
                    self.assertEqual([p.segment for p in s.terminals], [6, 17])
                    self.assertEqual([p.segment for p in s.ports], [17, 6])
                    self.assertEqual(s.kcl_error, 0)
                    self.assertAlmostEqual(s.network_loss, 0)
                    self.assertEqual(s.asymmetry, a.solution.asymmetry)
                    np.testing.assert_allclose(s.currents, bare.solution.currents, rtol=1e-9)
                    self.assertAlmostEqual(s.loss, bare.solution.loss, places=13)
                    for j, feed in enumerate(s.ports):
                        self.assertAlmostEqual(
                            s.terminals[1 - j].current, bare.solution.ports[j].current, places=12
                        )
                        phase = 6.283185308 * 0.22
                        line_current = (
                            1j
                            * (sign * s.ports[1 - j].voltage - np.cos(phase) * feed.voltage)
                            / (50 * np.sin(phase))
                        )
                        self.assertAlmostEqual(
                            feed.current, bare.solution.ports[j].current + line_current, places=12
                        )

    def test_singular_line_and_inconsistent_cp_measurements_are_rejected(self):
        singular = DIPOLES + "TL 1 6 2 6 50 .5\nEX 0 1 6 0 1\nXQ\nEN\n"
        changed = DIPOLES + """CP 1 6 2 6
EX 0 1 6 0 1
XQ
LD -1
EX 0 2 6 0 1
XQ
EN
"""
        for solver in (NEC2(), Galerkin()):
            with self.subTest(method=solver.name):
                with self.assertRaisesRegex(ArithmeticError, "Half-wave"):
                    solver.simulate(singular, subdivisions=PARTS)
                with self.assertRaisesRegex(antsolve.Unsupported, "structure changed"):
                    solver.simulate(changed, subdivisions=PARTS)
