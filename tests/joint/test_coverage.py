"""Conformal dielectrics with exposed metal and radial air layers."""

from dataclasses import replace
from math import pi, sqrt
from unittest import TestCase

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import (
    Jacket,
    Port,
    TubePath,
    _coverage,
    _jacket,
    _polarization,
    align_jacket,
    round,
    round_dipole,
)
from tests.joint.test_jacket import EPS, A, B, bent
from tests.joint.test_projected import moments


class CoverageGeometry(TestCase):
    def test_two_cuts_in_one_bend_and_one_in_the_driven_span(self):
        # On this asymmetric path the arclength midpoint is in the arc.
        path = TubePath((0, 0, 0), (1, 0, 0))
        path.line(0.09, 1, drive=True).arc(0.04, (0, 1, 0), 1).line(0.07, 2)
        port = path.port(A)
        g = port.surface
        spec = Jacket(B, EPS, start=0.008, end=0.05)
        other = Port(g, np.arange(g.panels, dtype=float))
        left, right = align_jacket((port, other), spec)
        tube = left.surface
        self.assertIs(tube, right.surface)
        self.assertEqual(tube.panels, g.panels + 4)
        self.assertEqual(tube.m, g.m)
        length = 0.16 + 0.02 * pi
        self.assertAlmostEqual(sum(tube.length), length)
        self.assertAlmostEqual(tube.length @ left.drive, 1)
        self.assertAlmostEqual(tube.length @ right.drive, g.length @ other.drive)
        edges, spans, missing = _coverage._cuts(tube, spec)
        self.assertFalse(missing)
        np.testing.assert_allclose(
            edges[np.asarray(spans)] - length / 2, [[-0.05, -0.008], [0.008, 0.05]]
        )
        for x, y in zip(tube.frame(-1, 1), g.frame(-1, 1), strict=True):
            np.testing.assert_allclose(x, y, atol=1e-15)
        self.assertEqual(align_jacket(tube, spec).panels, tube.panels)
        self.assertEqual(align_jacket(port, spec).surface.panels, tube.panels)
        self.assertFalse(tube.length.flags.writeable)
        self.assertFalse(left.drive.flags.writeable)

    def test_four_cuts_in_one_panel(self):
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(0.1, 1).tube(A)
        coat = Jacket(B, EPS, start=0.02, end=0.04)
        actual = align_jacket(tube, coat)
        np.testing.assert_allclose(actual.length, [0.01, 0.02, 0.04, 0.02, 0.01])

    def test_invalid_physical_cuts(self):
        port = bent()
        for spec in (
            Jacket(B, EPS, start=-0.1),
            Jacket(B, EPS, end=0.5),
            Jacket(B, EPS, start=0.2, end=0.1),
            Jacket(B, EPS, start=1e-18),
            Jacket(B, EPS, end=[0.1]),
            Jacket(B, EPS, start=torch.tensor(0.2, requires_grad=True)),
        ):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                align_jacket(port, spec)
        with self.assertRaisesRegex(ValueError, "share"):
            align_jacket((port, bent()), Jacket(B, EPS))

    def test_preflight_and_full_equivalence(self):
        tube = bent().surface
        plain = _jacket.layers((tube,), 1, Jacket(B, EPS))[0]
        explicit = _jacket.layers((tube,), 1, Jacket(B, EPS, start=0, inner_radius=A))[0]
        self.assertEqual(plain, explicit)
        for spec, error in (
            (Jacket(B, EPS, start=0.011), "align_jacket"),
            (Jacket(B, EPS, inner_radius=0.99 * A), "inner_radius"),
            (Jacket(B, EPS, inner_radius=A * 1.00001), "air layer"),
            (Jacket(B, EPS, inner_radius=B * 0.99999), "thickness"),
            (Jacket(B, EPS, inner_radius=B), "inner_radius"),
            (Jacket(B, EPS, inner_radius=torch.tensor(A, requires_grad=True)), "fixed"),
        ):
            with self.subTest(spec=spec), self.assertRaisesRegex(ValueError, error):
                _jacket.layers((tube,), 1, spec)
        spec = Jacket(B, EPS, start=0.02, inner_radius=1.1 * A)
        limit = 0.05 / (B * sqrt(abs(EPS)))
        with self.assertRaisesRegex(ValueError, "electrically thin.*0.05"):
            _jacket.layers((tube,), 1.0001 * limit, spec)
        layers = _jacket.layers((tube,), 0.9999 * limit, spec)
        d = _polarization.sizes(tube)[0]
        table = 8 * (3 * d + 28) ** 2
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            _jacket.workspace((tube,), layers, (), 8, table - 1, columns=1)


class CoverageBasis(TestCase):
    def test_both_curved_cuts_and_radial_gap(self):
        # Both internal ends are inside bends. The outer ends leave
        # bare metal, which carries no projected polarization current.
        spec = Jacket(B, EPS, start=0.024, end=0.35, inner_radius=1.1 * A)
        tube = align_jacket(bent(m=2), spec).surface
        k = 4.0
        layer = _jacket.layers((tube,), k, spec)[0]
        shell = replace(tube, a=spec.inner_radius)
        energy, trace, lift = _coverage.material(tube, shell, layer, k, 8)
        self.assertGreater(torch.linalg.eigvalsh(energy).min().item(), 0)
        p = 2 * tube.m + 1
        side = np.zeros((tube.panels, p + 1))
        side[:, 0] = tube.length
        ends = np.zeros(28)
        ends[::7] = shell.a
        charge = np.r_[side.ravel(), side.ravel(), ends]
        np.testing.assert_allclose(charge @ trace.numpy(), 0, atol=1e-17)
        metal, _ = moments(tube, B)
        vectors, divergence = round.maps(tube, k)
        expected = []
        bare = np.ones(tube.panels, dtype=bool)
        for start, stop in layer.intervals:
            bare[start:stop] = False
            piece = _coverage.subpath(shell, start, stop)
            _, moment = moments(piece, B)
            local = _polarization.trace(piece, B).numpy()
            expected.append(moment @ local)
        exact = np.hstack(expected)
        actual = -metal @ divergence @ lift.numpy()
        np.testing.assert_allclose(actual, exact, rtol=1e-11, atol=1e-16)
        samples = (vectors @ lift.numpy()).reshape(tube.panels, 3 * p + 1, -1)
        np.testing.assert_array_equal(samples[bare], 0)

    def test_inductance_of_a_detached_sleeve(self):
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(0.1, 2).tube(A, m=1)
        inner = 1.16 * A
        b = torch.tensor(B, dtype=torch.float64)
        matrix = _jacket._inductance(tube, b, inner)
        t, weights = np.polynomial.legendre.leggauss(24)
        radius = inner + (B - inner) * (1 + t) / 2
        weights *= radius
        mean = np.average(np.log(radius / A), weights=weights) / (2 * pi)
        first = (1 - (weights @ (A / radius)) / (weights @ (radius / A))) / (8 * pi)
        mass = tube.length.sum() / 3
        np.testing.assert_allclose(
            matrix.diag()[:3], mass * np.array([mean, first, first]), rtol=5e-15, atol=0
        )


class CoverageSolve(TestCase):
    def test_two_coated_legs_with_exposed_drive_and_tips(self):
        # One loose sleeve and one in contact, both leaving the continuous
        # 10 mm drive and the last 5 mm at each tip bare.
        covers = (
            Jacket(B, EPS, start=0.005, end=0.145, inner_radius=1.1 * A),
            Jacket(B, EPS, start=0.005, end=0.145),
        )
        ports = tuple(
            align_jacket(
                round_dipole((x, 0, 0), (x, 0, 0.3), A, 0.01, arm=3, parts=1, m=1),
                cover,
            )
            for x, cover in zip((0, 0.02), covers, strict=True)
        )
        system = DefaultSolver().prepare_surfaces(
            ports, frequency_hz=190e6, order=8, conductivity=(58e6, None)
        )
        y = system.admittance_matrix(jacket=covers)
        torch.testing.assert_close(y, y.T, rtol=2e-9, atol=1e-13)
        drives = torch.tensor([[1, -0.5j], [0, 1]], dtype=torch.complex128)
        for v, state in zip(drives, system.solve_drives(drives, jacket=covers), strict=True):
            torch.testing.assert_close(state.current, y @ v, rtol=1e-9, atol=1e-13)
            self.assertTrue((state.jacket_losses > 0).all())
            self.assertGreater(state.conductor_losses[0], 0)
            torch.testing.assert_close(
                state.accepted_power,
                state.radiated_power(order=12) + state.dissipated_power(),
                rtol=3e-6,
                atol=1e-13,
            )

    def test_outer_radius_material_derivative_and_cache(self):
        port = round_dipole((0, 0, 0), (0, 0, 0.3), A, 0.01, arm=5, parts=2, m=0)
        spec = Jacket(B, EPS, start=0.005, end=0.145, inner_radius=1.1 * A)
        system = DefaultSolver().prepare_surfaces(
            align_jacket(port, spec), frequency_hz=190e6, order=8
        )
        bare = system.solve()
        air = system.solve(jacket=replace(spec, epsilon_r=1))
        torch.testing.assert_close(air.current, bare.current, rtol=0, atol=0)
        self.assertEqual(air.jacket_losses.item(), 0)
        original = system.solve(jacket=spec)
        for alternate in (replace(spec, end=None), replace(spec, inner_radius=1.2 * A)):
            changed = system.solve(jacket=alternate)
            self.assertGreater(abs(original.impedance - changed.impedance), 0.1)
        torch.testing.assert_close(
            system.solve(jacket=spec).current, original.current, rtol=0, atol=0
        )

        def response(x):
            b, e = x.unbind()
            layer = replace(spec, outer_radius=b / 1000, epsilon_r=e + 1j * EPS.imag)
            state = system.solve(jacket=layer)
            return torch.stack(
                (state.impedance.real, state.impedance.imag, state.jacket_losses[0] * 1e6)
            )

        x = torch.tensor([1.5, 2.3], dtype=torch.float64)
        forward = torch.func.jacfwd(response)(x)
        reverse = torch.func.jacrev(response)(x)
        torch.testing.assert_close(forward, reverse, rtol=1e-7, atol=1e-8)
        for j, step in enumerate(torch.diag(x * 1e-4)):
            diff = (response(x + step) - response(x - step)) / (2 * step[j])
            torch.testing.assert_close(forward[:, j], diff, rtol=3e-5, atol=1e-6)


class ClosedCoverage(TestCase):
    def test_one_sleeve_through_the_periodic_ring(self):
        from tests.joint.fixtures import square

        for m in (0, 2):
            tube = square().tube(A, m=m, closed=True)
            for start, exposed, pieces in ((0, 0, 0), (0.003, 0, 1), (0.003, 0.004, 2)):
                spec = Jacket(
                    B,
                    EPS,
                    start=start,
                    end=tube.length.sum() / 2 - exposed,
                    inner_radius=1.1 * A,
                )
                t = align_jacket(tube, spec)
                self.assertTrue(t.closed)
                layer = _jacket.layers((t,), 4.0, spec)[0]
                shell = replace(t, a=spec.inner_radius)
                energy, trace, lift = _coverage.material(t, shell, layer, 4.0, 8)
                d, size, rows, max_rim, _ = _coverage.workspace(t, layer, 8, None)
                self.assertEqual(max_rim, 14 if pieces else 0)
                self.assertEqual((len(energy), rows), (size, 3 * d + 14 * pieces))
                self.assertEqual(trace.shape, (rows - d, size))
                self.assertEqual(lift.shape, (t.n, size))
                weights = np.zeros(rows - d)
                weights[: 2 * d : 2 * m + 2] = np.tile(t.length, 2)
                weights[2 * d :: 7] = shell.a
                np.testing.assert_allclose(weights @ trace.numpy(), 0, atol=1e-17)
                if not exposed:
                    # Some axial polarization must be able to cross the
                    # first ring continuously, with no artificial end cap.
                    self.assertGreater(abs(lift[(t.rings - 1) * (2 * m + 1)]).max(), 0)

    def test_same_physical_cut_before_and_after_moving_the_seam(self):
        from tests.joint.fixtures import square

        def solve(first):
            port = square(cut=first).port(A, m=1, closed=True)
            half = port.surface.length.sum() / 2
            # Cuts 2 and 6 are opposite along the same square. Leave
            # 3 mm bare in each direction from the start of its first bend.
            spec = Jacket(B, EPS, end=half - 0.003) if first == 2 else Jacket(B, EPS, start=0.003)
            return DefaultSolver().solve_surfaces(
                align_jacket(port, spec), frequency_hz=500e6, order=8, jacket=spec
            )

        a, b = solve(2), solve(6)
        torch.testing.assert_close(a.current, b.current, rtol=1e-8, atol=1e-13)
        torch.testing.assert_close(a.jacket_losses, b.jacket_losses, rtol=1e-8, atol=1e-15)
        torch.testing.assert_close(
            a.accepted_power,
            a.radiated_power(order=12) + a.dissipated_power(),
            rtol=1e-7,
            atol=1e-13,
        )
