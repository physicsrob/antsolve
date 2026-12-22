"""Continuous insulation through periodic seams and the upper electrical-size limit."""

from math import pi, sqrt
from unittest import TestCase

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.axial import VoltageSpan
from antsolve.solvers.joint import (
    Jacket,
    TubePath,
    _jacket,
    _polarization,
    _projected,
    round,
    round_dipole,
)
from antsolve.solvers.joint.types import K_PER_HZ
from tests.joint.test_closed import square

A, B = 0.0003175, 0.0018542
LENGTH, SPAN = 0.2032, 0.002
EPS = 2.3 - 0.01j


class ElectricalSize(TestCase):
    def test_full_field_at_upper_edge(self):
        # Straight control on the cross section of the eight-inch square.
        # Use the same continuous metal, flush tips and 2 mm source in both.
        hz = 0.08999 / (K_PER_HZ * B * sqrt(abs(EPS)))
        # Grade both margins of each arm to resolve the four field discontinuities.
        path = TubePath((0, 0, -LENGTH / 2), (0, 0, 1))
        run = (LENGTH - SPAN) / 4
        path.line(run, 24, grading=3).line(run, 24, grading=-3)
        path.line(SPAN, 8, drive=True)
        path.line(run, 24, grading=3).line(run, 24, grading=-3)
        port = path.port(A, m=0)
        layer = Jacket(B, EPS)
        solver = DefaultSolver()
        state = solver.solve_surfaces(port, frequency_hz=hz, jacket=layer, order=8)
        axial = solver.solve_dipole(
            length=LENGTH,
            radius=A,
            frequency_hz=hz,
            feed=VoltageSpan(SPAN),
            jacket=layer,
        )
        torch.testing.assert_close(state.current, axial.current, rtol=6e-4, atol=0)
        torch.testing.assert_close(
            state.jacket_losses[0], axial.absorbed_power(), rtol=2e-3, atol=0
        )

    def test_qualified_range(self):
        tube = TubePath((0, 0, 0), (1, 0, 0)).line(LENGTH, 2).tube(A)
        for b, eps, limit in (
            (B, EPS, 0.09),
            (6 * A, 3.0, 0.09),
            (6.01 * A, EPS, 0.05),
            (B, 3.01, 0.05),
            (B, 1 - 2.9j, 0.05),
        ):
            with self.subTest(b=b, eps=eps):
                k = limit / (b * sqrt(abs(eps)))
                layer = Jacket(b, eps)
                _jacket.layers((tube,), k * 0.99999, layer)
                with self.assertRaisesRegex(ValueError, f"electrically thin.*{limit}"):
                    _jacket.layers((tube,), k * 1.00001, layer)


class ContinuousLoop(TestCase):
    def test_periodic_flux_and_charge(self):
        b = torch.tensor(B, dtype=torch.float64)
        for m in (0, 1, 3):
            tube = square().tube(A, m=m, closed=True)
            p, n = 2 * m + 1, tube.panels
            d, size = _polarization.sizes(tube, ends=True)
            self.assertEqual((d, size), ((p + 1) * n, (3 * p + 1) * n))
            trace = _polarization.trace(tube, b, ends=True)
            self.assertEqual(trace.shape, (2 * d, size))
            width = np.tile(tube.length, 2)
            net = width @ trace[:: p + 1].numpy()
            np.testing.assert_allclose(net, 0, atol=1e-18)
            # A uniform, circulating axial flux has no bound charge. It
            # still induces an axial current through every ring of metal.
            flux = torch.zeros(size, dtype=torch.float64)
            flux[2 * n * p : 3 * n * p : p] = 1
            self.assertFalse((trace @ flux).any())
            k = 29.0
            lift = _projected.current(tube, k, b, trace)
            current = (lift @ flux).numpy()
            v, charge = round.maps(tube, k)
            np.testing.assert_allclose(charge @ current, 0, atol=1e-16)
            samples = (v @ current).reshape(n, -1)
            np.testing.assert_allclose(samples[:, [0, p]], k * A, atol=1e-17, rtol=0)
            metric = _polarization.material(tube, b, ends=True)
            self.assertEqual(metric.shape, (size, size))
            self.assertGreater(torch.linalg.eigvalsh(metric).min().item(), 0)
            energy = tube.length.sum() * A**2 / (pi * (B**2 - A**2))
            self.assertAlmostEqual((flux @ metric @ flux).item(), energy, places=14)
            # The six interior profiles include one set through the seam.
            width = size + _polarization._EXTRA * n
            with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
                _polarization.workspace(tube, b, 8, 8 * width**2 - 1, ends=True)

    def test_move_seam_across_drive_and_corner(self):
        def solve(cut):
            port = square(cut=cut).port(A, m=1, closed=True)
            return DefaultSolver().solve_surfaces(
                port,
                frequency_hz=1.43e9,
                order=8,
                conductivity=58e6,
                jacket=Jacket(B, EPS),
            )

        a, b = solve(0), solve(2)
        self.assertGreater(a.jacket_losses[0], 0)
        self.assertGreater(a.conductor_losses[0], 0)
        torch.testing.assert_close(a.current, b.current, rtol=1e-9, atol=1e-13)
        torch.testing.assert_close(a.jacket_losses, b.jacket_losses, rtol=1e-9, atol=1e-15)
        torch.testing.assert_close(
            a.accepted_power,
            a.radiated_power(order=12) + a.dissipated_power(),
            rtol=1e-7,
            atol=1e-13,
        )

    def test_air_limit_and_derivatives(self):
        port = square(cut=2).port(A, m=1, closed=True)
        system = DefaultSolver().prepare_surfaces(port, frequency_hz=1.43e9, order=8)
        bare = system.solve()
        air = system.solve(jacket=Jacket(B, 1))
        torch.testing.assert_close(air.current, bare.current, rtol=0, atol=0)
        self.assertEqual(air.jacket_losses[0], 0)

        def response(x):
            radius, real, loss = x.unbind()
            layer = Jacket(B * radius, real - 1j * loss)
            state = system.solve(jacket=layer)
            z = state.impedance
            return torch.stack((z.real, z.imag, 1e6 * state.jacket_losses[0]))

        x = torch.tensor([1, 2.3, 0.01], dtype=torch.float64)
        direction = torch.tensor([0.4, -0.7, 0.02], dtype=torch.float64)
        _, slope = torch.func.jvp(response, (x,), (direction,))
        reverse = torch.func.jacrev(response)(x) @ direction
        h = 1e-4
        centered = (response(x + h * direction) - response(x - h * direction)) / (2 * h)
        torch.testing.assert_close(slope, reverse, rtol=2e-8, atol=1e-8)
        torch.testing.assert_close(slope, centered, rtol=2e-6, atol=1e-6)

    def test_mutual_reaction_with_open_jacket(self):
        # Only the straight tube contributes rim charges. The closed
        # tube still couples to them through both cylindrical sheets.
        loop = square().port(A, m=0, closed=True)
        rod = round_dipole((-0.04, 0, 0.02), (0.04, 0, 0.02), A, SPAN, m=0, arm=3)
        system = DefaultSolver().prepare_surfaces((loop, rod), frequency_hz=1.43e9, order=8)
        layers = (Jacket(B, EPS), Jacket(0.001, 1.8 - 0.1j))
        y = system.admittance_matrix(jacket=layers)
        self.assertGreater(y[0, 1].abs(), 1e-6)
        torch.testing.assert_close(y, y.T, rtol=1e-10, atol=1e-13)
        v = torch.tensor([1.0, 0.4j], dtype=torch.complex128)
        state = system.solve(jacket=layers, voltage=v)
        self.assertTrue((state.jacket_losses > 0).all())
        torch.testing.assert_close(state.current, y @ v, atol=1e-13, rtol=1e-9)
        torch.testing.assert_close(
            state.accepted_power,
            state.radiated_power(order=12) + state.dissipated_power(),
            rtol=1e-7,
            atol=1e-13,
        )
