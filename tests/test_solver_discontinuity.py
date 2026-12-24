"""EX 5 endpoint, charge jump and field-work tests on one straight wire."""

import unittest
import warnings
import weakref
from fractions import Fraction
from unittest.mock import patch

import numpy as np
import torch

from antsolve import NEC2, Galerkin, Unsupported, parse_program
from antsolve.kernels import NEC2 as profile
from antsolve.kernels.extension import Dense
from antsolve.solvers.integrals import assembly, cylinder
from antsolve.solvers.problem import (
    ChargeDiscontinuity,
    Conditions,
    Conductivity,
    Sampling,
    Wires,
)
from tests.fixtures import FIXTURES
from tests.fixtures.cards import card
from tests.fixtures.ngf import DIPOLE, FEED
from tests.reference.execution import _shared_nec2
from tests.test_discontinuity_kernel import controls


def synthetic(name, model):
    (wire,) = model.wires
    ((tag, index, v),) = model.sources
    lines = [
        f"CE EX 5 inclined dipole {name}",
        card("GW", (wire.tag, wire.n), *wire.a, *wire.b, wire.radius),
        "GE",
        card("FR", (0, 1, 0, 0), model.f),
    ]
    for kind, t, i, j, sigma, _, _ in model.loads:
        lines.append(card("LD", (kind, t, i, j)) + f"{sigma:10.3E}")
    lines.extend([card("EX", (5, tag, index, 0), v.real, v.imag), "XQ", "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")


GUIDE = FIXTURES / "printed/guide01-04.nec"
UNEQUAL = (1, 2, 1, 3, 1, 1, 1)
V = 0.7 - 0.25j


def _deck(parts, loaded):
    n = 7 * parts
    fourth = 3 * parts + 1
    source = 2 * parts + 1
    load = f"LD 5 1 {fourth} {4 * parts} 1e5\n" if loaded else ""
    return (
        f"CE\nGW 1 {n} 0 0 -.25 0 0 .25 .001\nGE\n{load}"
        f"FR 0 1 0 0 250\nEX 5 1 {source} 0 .7 -.25\n"
        "NE 0 1 1 1 .1 .2 .3\nNH 0 1 1 1 .1 .2 .3\nRP 0 3 1 0 20 0 60 0\nEN\n"
    )


class DiscontinuityDeck(unittest.TestCase):
    def test_pinned_guide_and_tilted_controls_on_the_entered_cuts(self):
        decks = {"guide": GUIDE.read_bytes().split(b"NX\n")[1] + b"EN\n"}
        decks.update({name: synthetic(name, m) for name, m in controls().items()})
        for dialect in ("free", "fixed-bz"):
            for case, data in decks.items():
                with self.subTest(dialect=dialect, case=case):
                    native = NEC2().simulate(data, dialect=dialect)
                    self.assertEqual(_shared_nec2(native), "checked")
                    trial = Galerkin().simulate(data, dialect=dialect)
                    self.assertEqual(trial.program, native.program)
                    for action in trial.results:
                        (port,) = action.solution.ports
                        self.assertIn(f"{port.tag:5d} *{port.segment:4d}", trial.listing)
                        self.assertGreater(port.power, 0)
                        self.assertNotEqual(
                            port.current, action.solution.currents[port.segment - 1]
                        )

    def test_uniform_subdivision_matches_an_explicit_deck_at_the_same_boundary(self):
        for method in (NEC2(), Galerkin()):
            for loaded in (False, True):
                for k in (2, 3):
                    with self.subTest(method=method.name, k=k, loaded=loaded):
                        a = method.simulate(_deck(1, loaded), subdivisions=k)
                        b = method.simulate(_deck(k, loaded))
                        self.assertEqual(a.results[0].solution.ports[0].segment, 3)
                        self.assertEqual(b.results[0].solution.ports[0].segment, 2 * k + 1)
                        for x, y in zip(a.results, b.results, strict=True):
                            np.testing.assert_allclose(x.impedances, y.impedances, rtol=1e-9)
                            np.testing.assert_allclose(x.solution.loss, y.solution.loss, rtol=1e-9)
                            for p, q in zip(x.observations, y.observations, strict=True):
                                np.testing.assert_allclose(
                                    p.values, q.values, rtol=1e-9, atol=1e-13
                                )
                        if k == 3:
                            x, y = a.results[0].solution, b.results[0].solution
                            np.testing.assert_allclose(x.currents, y.currents[1::3], rtol=1e-9)
                            np.testing.assert_allclose(
                                x.charge, y.charge[1::3], rtol=1e-9, atol=1e-22
                            )

    def test_orientation_preserves_current_and_reverses_charge_when_feed_lengths_match(self):
        pair = controls()
        for method in (NEC2(), Galerkin()):
            # Preserve both the physical cuts and the QDSRC normalization length.
            for cuts in ((1,) * 7, (1, 1, 1, 3, 2, 1, 1)):
                with self.subTest(method=method.name, cuts=cuts):

                    def run(name, parts):
                        data = synthetic(name, pair[name])
                        return method.simulate(data, subdivisions=parts).results[0].solution

                    a, b = run("inclined", cuts), run("reverse", cuts[::-1])
                    np.testing.assert_allclose(a.ports[0].current, b.ports[0].current, rtol=1e-6)
                    np.testing.assert_allclose(a.currents, b.currents[::-1], rtol=1e-6)
                    np.testing.assert_allclose(a.charge, -b.charge[::-1], rtol=1e-6)

    def test_unequal_forward_piece_matches_two_native_listings(self):
        # Both pinned builds, explicitly entering the five GW spans. The feed
        # at z = -0.0625 is the first end of child 5 and reporting segment 4.
        cuts = (1, 1, 2, 1, 3, 1, 1, 1)
        for load, expected in (
            ("", 2.90812e-3 + 3.26284e-3j),
            ("LD 5 1 0 0 3.72e7\n", 2.91628e-3 + 3.25915e-3j),
        ):
            deck = (
                "CE\nGW 1 8 0 0 -.25 0 0 .25 .001\nGE\nFR 0 1 0 0 250\n"
                + load
                + "EX 5 1 4 0 .7 -.25\nXQ\nEN\n"
            )
            run = NEC2().simulate(deck, subdivisions=cuts)
            (port,) = run.results[0].solution.ports
            self.assertEqual(port.segment, 4)
            np.testing.assert_allclose(
                [port.current.real, port.current.imag],
                [expected.real, expected.imag],
                atol=5e-9,
                rtol=0,
            )

    def test_switching_source_type_or_location_reuses_the_operator(self):
        body = _deck(1, True).split("EX 5")[0]
        text = body + "EX 0 1 3 0 .7 -.25\nXQ\nEX 5 1 3 0 .7 -.25\nXQ\nNE 0 1 1 1 .1 .2 .3\n"
        text += "EX 5 1 4 0 .7 -.25\nXQ\nEX 5 1 3 0 .25 .7\nXQ\nEN\n"
        for method in (NEC2(), Galerkin()):
            with (
                self.subTest(method=method.name),
                patch.object(Dense, "factor", wraps=Dense.factor) as factor,
                patch.object(assembly, "wire_map", wraps=assembly.wire_map) as tested,
                patch("antsolve.backend.execute", side_effect=AssertionError),
            ):
                ordinary, first, same, moved, rotated = method.simulate(
                    text, subdivisions=UNEQUAL
                ).results
                self.assertEqual(factor.call_count, 1)
                self.assertEqual(tested.call_count, int(isinstance(method, Galerkin)))
                self.assertIs(same.solution, first.solution)
                self.assertNotEqual(ordinary.impedances, first.impedances)
                self.assertNotEqual(first.impedances, moved.impedances)
                np.testing.assert_allclose(first.impedances, rotated.impedances)
                np.testing.assert_allclose(1j * first.solution.currents, rotated.solution.currents)

    def test_ordinary_and_sparse_drives_release_the_dense_test_map(self):
        solver = Galerkin()
        original = assembly.wire_map
        maps = []

        def capture(*args, **kwargs):
            tested, mean = original(*args, **kwargs)
            maps.append(weakref.ref(tested))
            return tested, mean

        body = _deck(1, True).split("EX 5")[0] + "EX 0 1 3 0 .7 -.25\nXQ\n"
        for next_drive in ("EX 0 1 4 0 1", "EX 5 1 4 0 1"):
            with (
                self.subTest(drive=next_drive),
                patch.object(assembly, "wire_map", side_effect=capture),
            ):
                program = parse_program(body + next_drive + "\nXQ\nEN\n")
                stream = solver.execute(program, subdivisions=UNEQUAL)
                first = next(stream)
                self.assertIsNone(maps[-1](), "dense test map kept for a later drive")
                (second,) = stream
                self.assertNotEqual(first.impedances, second.impedances)

    def test_jump_map_lifetime_across_a_sweep_save_and_load_changes(self):
        solver = Galerkin()
        original = assembly.wire_map
        maps = []

        def capture(*args, **kwargs):
            tested, mean = original(*args, **kwargs)
            maps.append(weakref.ref(tested))
            return tested, mean

        dipole = DIPOLE.replace("GW 1 7 ", "GW 1 21 ")
        drives = [f"EX 5 1 {i} 0 1\nXQ\n" for i in range(2, 21)]
        load = "LD 5 1 0 0 5.8e7\n"
        deck = dipole + "WG\n" + "".join(drives) + "WG\n"
        deck += load + FEED + drives[0] + "LD -1\n" + FEED + "EN\n"
        # A dense sweep, a sparse jump and no jumps on three distinct setups.
        with patch.object(assembly, "wire_map", side_effect=capture):
            stream = solver.execute(parse_program(deck))
            save = next(stream)
            self.assertIsNotNone(maps[0]())
            sweep = [next(stream) for _ in drives]
            self.assertIs(next(stream).file, save.file)
            self.assertIsNotNone(maps[0]())
            loaded = next(stream)
            self.assertIsNone(maps[0]())
            self.assertIsNone(maps[1]())
            jump = next(stream)
            unloaded = next(stream)
            self.assertIsNone(maps[2]())
            self.assertIsNone(next(stream, None))
            self.assertEqual(len(maps), 3)
        for actual, drive in zip(
            [*sweep, loaded, jump, unloaded],
            [*drives, load + FEED, load + drives[0], FEED],
            strict=True,
        ):
            (fresh,) = solver.simulate(dipole + drive + "EN\n").results
            np.testing.assert_allclose(actual.impedances, fresh.impedances)
            np.testing.assert_allclose(actual.solution.currents, fresh.solution.currents)

    def test_explicit_drive_schedule_rejects_unplanned_locations(self):
        x = torch.tensor([0.5, 250.0, 1.0], dtype=torch.float64)
        source = ChargeDiscontinuity(Fraction(2, 7), V)
        for solver in (NEC2(), Galerkin()):
            for positions in ((), (Fraction(1, 7),), tuple(Fraction(i, 7) for i in (1, 3, 4, 5))):
                with self.subTest(method=solver.name, positions=positions):
                    system = solver.prepare(
                        _wire(x),
                        Sampling.from_counts((7,), 1),
                        250e6,
                        conditions=Conditions(jump_positions=positions),
                    )
                    with self.assertRaisesRegex(ValueError, "scheduled drives"):
                        system.discontinuity(source)

    def test_parser_scope_is_preserved(self):
        for extra in ("EK", "GN 1", "LD 0 1 3 3 10", "CP 1 2 1 3", "TL 1 2 1 4 50 .1"):
            deck = _deck(1, False).replace("EX 5", extra + "\nEX 5")
            for method in (NEC2(), Galerkin()):
                with self.subTest(method=method.name, extra=extra), self.assertRaises(Unsupported):
                    method.simulate(deck, subdivisions=2)


def _wire(x):
    length, _, radius_mm = x
    top = length * x.new_tensor([0, 0, 0.5])
    return Wires((-top, top), ((0, 1),), (radius_mm * 0.001,))


def _loaded(method, cuts, x, conductivity):
    system = method.prepare(
        _wire(x),
        Sampling.from_counts((7,), cuts),
        x[1] * 1e6,
        conditions=Conditions(loads=(Conductivity(0, conductivity),)),
    )
    source = ChargeDiscontinuity(Fraction(2, 7), V)
    return system, system.discontinuity(source)


def _integrate(system, response):
    """Direct double Gauss integration of the z-directed electric Green tensor.

    Evaluate the field on a line one radius off the wire. Differentiate the
    scalar Green function directly, without the endpoint or panel formulas
    used in operator assembly.
    """
    g = system.geometry
    length = g.length.numpy()
    radius = g.radius[0].item()
    wave = g.wavelength.item()
    k = profile.two_pi
    nodes, weights = np.polynomial.legendre.leggauss(128)
    s = length[:, None] * nodes / 2
    w = (length[:, None] * weights / 2).flatten()
    basis = np.stack((np.ones_like(s), np.sin(k * s), np.cos(k * s) - 1), axis=2)
    test = (basis @ system.trial.numpy()).reshape(len(w), -1)
    positions = (g.center[:, 2, None].numpy() + s).flatten()
    a, b, c = (v.numpy()[:, None] for v in response._abc)
    current = (a + b * np.sin(k * s) + c * np.cos(k * s)).flatten()
    voltage = []
    for z in positions.reshape(-1, len(nodes)):
        dz = z[:, None] - positions
        r = np.hypot(dz, radius)
        green = np.exp(-1j * k * r) / r
        # d²G/dz² divided by G.
        second = ((3 + 3j * k * r - (k * r) ** 2) * (dz / r) ** 2 - 1 - 1j * k * r) / r**2
        voltage.append((green * (k * k + second)) @ (w * current))
    drop = 1j * profile.eta / (4 * np.pi * k) * np.concatenate(voltage)
    # ZINT is in its high-frequency range here. Lengths are in wavelengths.
    resistance = np.sqrt(30 / (5e5 * wave)) / radius
    drop += (1 + 1j) * resistance * current
    loss = 0.5 * resistance * (w @ abs(current) ** 2)
    # Apply the surface correction at twice the solve order to the
    # actual (discontinuous-slope) current, including its impressed part.
    raw = torch.tensor(np.stack([a + c, b, c], axis=1), dtype=torch.complex128).flatten()
    correction = cylinder.correct(raw.new_zeros((len(raw), len(raw))), g, order=24)
    surface = system.trial.flatten(0, 1).mH @ (correction @ raw)
    return test.conj().T @ (w * drop) + surface.numpy(), loss


class DiscontinuityWork(unittest.TestCase):
    def test_endpoint_current_and_signed_charge_jump(self):
        x = torch.tensor([0.5, 250.0, 1.0], dtype=torch.float64)
        for method in (NEC2(), Galerkin()):
            for cuts in (1, 2, UNEQUAL):
                with self.subTest(method=method.name, cuts=cuts):
                    system, result = _loaded(method, cuts, x, 1e6)
                    g = system.geometry
                    i = sum(system.cells.parts[:2])
                    a, b, c = result._abc
                    phase = profile.pi * g.length
                    s, t = phase.sin(), phase.cos()
                    left = a[i - 1] + b[i - 1] * s[i - 1] + c[i - 1] * t[i - 1]
                    right = a[i] - b[i] * s[i] + c[i] * t[i]
                    torch.testing.assert_close(
                        result.port_currents_a[0], right, rtol=1e-10, atol=1e-14
                    )
                    torch.testing.assert_close(left, right, rtol=1e-10, atol=1e-14)
                    q = 1j / (system.hz * g.wavelength)
                    rho_left = q * (b[i - 1] * t[i - 1] - c[i - 1] * s[i - 1])
                    rho_right = q * (b[i] * t[i] + c[i] * s[i])
                    expected = (
                        0.01666666667
                        * V
                        / ((torch.log(g.length[i] / g.radius[i]) - 1) * system.hz * g.wavelength)
                    )
                    torch.testing.assert_close(
                        rho_right - rho_left, expected, atol=1e-20, rtol=1e-9
                    )

    def test_integrated_field_and_conductor_drop_equal_the_impressed_point_work(self):
        x = torch.tensor([0.5, 250.0, 5.0], dtype=torch.float64)
        for cuts in (1, 2, UNEQUAL):
            with self.subTest(cuts=cuts):
                system, response = _loaded(Galerkin(), cuts, x, 5e5)
                drop, loss = _integrate(system, response)
                i = sum(system.cells.parts[:2])
                d = profile.pi * system.geometry.length[i].item()
                trace = np.array([1, -np.sin(d), np.cos(d) - 1]) @ system.trial[i].numpy()
                target = trace.conj() * V
                self.assertLess(np.linalg.norm(drop - target) / np.linalg.norm(target), 1e-8)
                np.testing.assert_allclose(loss, response.loss_w, rtol=1e-8)

    def test_guide_power_by_independent_far_and_wire_quadrature(self):
        x = torch.tensor([0.5, 300.0, 0.01], dtype=torch.float64)
        u, w = np.polynomial.legendre.leggauss(20)
        theta = torch.from_numpy(np.arccos(u))
        source = ChargeDiscontinuity(Fraction(1, 2), 1)
        for cuts in (1, 2, 4, (1, 1, 1, 2, 1, 3, 1, 1)):
            for loads in ((), (Conductivity(0, 3.72e7),)):
                with self.subTest(cuts=cuts, loads=loads):
                    system = Galerkin().prepare(
                        _wire(x),
                        Sampling.from_counts((8,), cuts),
                        300e6,
                        conditions=Conditions(loads=loads),
                    )
                    result = system.discontinuity(source)
                    et, ep = result.far_field(theta, 0 * theta)
                    far = (
                        np.pi / profile.eta * (w @ (et.abs().square() + ep.abs().square()).numpy())
                    )
                    local = 0
                    if loads:
                        a, b, c = (v.numpy() for v in result._abc)
                        phase = np.outer(u, system.geometry.length.numpy()) * profile.two_pi / 2
                        current = a + b * np.sin(phase) + c * np.cos(phase)
                        local = (
                            0.5
                            * (w / 2 @ abs(current) ** 2)
                            @ system.loads.distributed.numpy().real
                        )
                        np.testing.assert_allclose(result.loss_w, local, rtol=1e-9)
                    accepted = result.port_currents_a[0].real.item() / 2
                    self.assertAlmostEqual((far + local) / accepted, 1, delta=1e-4)

    def test_fixed_mesh_derivatives(self):
        x = torch.tensor([0.5, 250.0, 1.0], dtype=torch.float64)
        for method in (NEC2(), Galerkin()):
            with self.subTest(method=method.name):

                def measure(p):
                    _, result = _loaded(method, UNEQUAL, p, 1e6)
                    z = V / result.port_currents_a[0]
                    return torch.stack((z.real, z.imag, result.loss_w * 1000))

                reverse = torch.func.jacrev(measure)(x)
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                    )
                    torch.testing.assert_close(reverse, torch.func.jacfwd(measure)(x))
                steps = torch.diag(x.new_tensor([1e-5, 1e-2, 1e-4]))
                fd = torch.stack(
                    [(measure(x + d) - measure(x - d)) / (2 * d.sum()) for d in steps]
                ).T
                torch.testing.assert_close(reverse, fd, rtol=1e-5, atol=1e-8)
