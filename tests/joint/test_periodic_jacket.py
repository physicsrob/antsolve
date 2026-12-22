"""Continuous insulation through periodic seams and the upper electrical-size limit."""

from math import sqrt
from unittest import TestCase

import torch

from necneo import Modern
from necneo.solvers.axial import VoltageSpan
from necneo.solvers.joint import Jacket, TubePath, _jacket
from necneo.solvers.joint.types import K_PER_HZ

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
        solver = Modern()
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
