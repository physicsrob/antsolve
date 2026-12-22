"""Check multiple loaded branches by driving the individual pieces of a bare antenna."""

import unittest
from dataclasses import replace
from fractions import Fraction

import numpy as np
import torch

from antsolve import NEC2, Galerkin
from antsolve.design import Soil
from antsolve.design.physical import PerfectGround
from antsolve.solvers.problem import Conditions, Sampling, Series, Voltage, Wires


def _pieces(counts, parts):
    divided = iter(parts)
    for leg, n in enumerate(counts):
        for i in range(n):
            k = next(divided)
            for j in range(k):
                yield leg, Fraction(i * k + j, n * k), Fraction(i * k + j + 1, n * k)


class BranchLoads(unittest.TestCase):
    def test_three_port_termination_at_a_junction(self):
        coords = ((0, 0, 0.15), (-0.21, 0, 0.15), (0.17, 0, 0.15), (0, 0.12, 0.15))
        wires = Wires(
            tuple(torch.tensor(coords, dtype=torch.float64)),
            ((1, 0), (0, 2), (0, 3)),
            (torch.tensor(0.001, dtype=torch.float64),) * 3,
        )
        parts = (1,) * 6 + (2, 1, 3) + (1, 3, 2) + (1,) * 4 + (2, 2, 1, 1, 1)
        s = Sampling.from_counts((9, 7, 5), parts)
        # Each attachment ends at a child boundary inside a reporting interval.
        spans = (
            (0, Fraction(13, 18), Fraction(1)),
            (1, Fraction(0), Fraction(5, 14)),
            (2, Fraction(0), Fraction(1, 10)),
        )
        elements = ((64.0, 12e-9, 0.0), (17.0, 0.0, 27e-12), (12.0, 0.0, 0.0))
        loads = tuple(Series(i, *rlc, a, b) for (i, a, b), rlc in zip(spans, elements, strict=True))
        applied = np.array([0, 0, 1 - 0.3j])
        hz = 299.8e6
        omega = 2 * np.pi * hz
        z = np.array([64 + 1j * omega * 12e-9, 17 + 1 / (1j * omega * 27e-12), 12])
        # Compute the weights from coordinates, independently of Sampling.weights.
        pieces = tuple(_pieces(s.counts, s.parts))
        w = np.zeros((len(pieces), 3))
        for col, (leg, a, b) in enumerate(spans):
            for row, (wire, start, end) in enumerate(pieces):
                if leg == wire and a <= start < end <= b:
                    w[row, col] = (end - start) / (b - a)
        np.testing.assert_allclose(w.sum(0), 1)

        def drive(system, intervals, voltages):
            return system.excite(
                tuple(
                    Voltage(i, complex(v), a, b)
                    for (i, a, b), v in zip(intervals, voltages, strict=True)
                )
            )

        for method in (NEC2(), Galerkin()):
            options = [
                Conditions(),
                Conditions(ground=PerfectGround()),
                Conditions(ground=Soil(13, 0.005)),
            ]
            if isinstance(method, NEC2):
                options.append(Conditions(extended_kernel=True, cutoff_wavelengths=0.1))
            for env in options:
                with self.subTest(method=method.name, env=env):
                    bare = method.prepare(wires, s, hz, conditions=env)
                    y = np.column_stack(
                        [
                            w.T @ drive(bare, pieces, column).port_currents_a.numpy()
                            for column in w.T
                        ]
                    )
                    currents = np.linalg.solve(np.eye(3) + y @ np.diag(z), y @ applied)
                    expected = drive(bare, pieces, w @ (applied - z * currents))
                    load_loss = 0.5 * (z.real * abs(currents) ** 2).sum()
                    loaded = method.prepare(wires, s, hz, conditions=replace(env, loads=loads))
                    actual = drive(loaded, spans, applied)
                    for a, b in (
                        (actual.port_currents_a, currents),
                        (actual.loss_w, load_loss),
                        (actual.segment_currents_a, expected.segment_currents_a),
                        (actual.line_charge_c_per_m, expected.line_charge_c_per_m),
                    ):
                        error = np.linalg.norm(np.asarray(a) - np.asarray(b))
                        self.assertLess(error, 1e-8 * np.linalg.norm(np.asarray(b)))
