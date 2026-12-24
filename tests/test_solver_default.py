"""Power balance and reciprocity for the public solver and deck interface."""

import csv
import unittest

import numpy as np
import torch

import antsolve
from antsolve.solvers.problem import Conditions, Sampling, Wires
from tests.fixtures import FIXTURES, model
from tests.reference import scattering
from tests.reference.evaluate import field_power


class DefaultSolverChecks(unittest.TestCase):
    def test_optical_theorem(self):
        columns = ("body", "kind", "solver", "cuts")
        with (FIXTURES / "integrals" / "scattering.csv").open() as f:
            recorded = {tuple(r[k] for k in columns): r for r in csv.DictReader(f)}
        self.assertEqual(len(recorded), 36)
        for row in scattering.cases():
            key = tuple(str(row[k]) for k in columns)
            with self.subTest(case=key):
                ref = recorded.pop(key)
                for name in row.keys() - set(columns):
                    np.testing.assert_allclose(
                        row[name], float(ref[name]), rtol=3e-8, atol=3e-10, err_msg=name
                    )
                self.assertGreater(row["extinction_w"], 0)
                self.assertGreater(row["scattered_w"], 0)
                if row["body"] == "tilted":
                    self.assertEqual(row["loss_w"], 0)
                else:
                    self.assertGreater(row["loss_w"], 0)
                self.assertLess(abs(row["refinement"]), 1e-6)
                if row["solver"] == "default":
                    self.assertLess(abs(row["imbalance"]), 1e-3)
        self.assertFalse(recorded)

    def test_stepped_wires_reciprocity_and_work(self):
        # One change in radius. Each port covers a fixed 1/42 m of the 0.5 m dipole.
        joint = (-0.25 + 14 * 0.5 / 21, 0, 0)
        wires = (
            antsolve.Wire(1, 42, (-0.25, 0, 0), joint, 0.002),
            antsolve.Wire(2, 21, joint, (0.25, 0, 0), 0.001),
        )
        shape = Wires.from_model(antsolve.Model(wires, (), 300, ek=True))
        mesh = Sampling.from_counts((42, 21), 1)
        system = antsolve.DefaultSolver().prepare(
            shape, mesh, 300e6, conditions=Conditions(extended_kernel=True)
        )
        ports = tuple(mesh.voltage_on_segment(i, 1.0) for i in (31, 32, 33, 46, 47, 48))
        network = system.multiport(ports)
        volts = torch.eye(2, dtype=torch.complex128).repeat_interleave(3, dim=0) / 3
        y = volts.mH @ network.admittance_s @ volts
        state = network.excite(volts[:, 0])
        low, high = (field_power(state, n) for n in (12, 24))
        accepted = y[0, 0].real.item() / 2
        self.assertGreater(accepted, 0)
        self.assertLess(abs(high / accepted - 1), 0.001)
        self.assertLess(abs(1 - low / high), 0.0001)
        a, b = 1000 * y[0, 1].item(), 1000 * y[1, 0].item()
        self.assertLess(abs(2 * (a - b) / (a + b)), 1e-9)
        z = 1 / y[0, 0].item()
        np.testing.assert_allclose(
            [z.real, z.imag, a.real, a.imag],
            [84.2755351842, 30.5535610039, 7.74399033167, -3.75391860721],
            rtol=3e-8,
            atol=1e-9,
        )

    def test_w4rnl_exchange_through_public_deck(self):
        prefix = model("w4rnl").read_text().split("EX ")[0]
        drives = "".join(f"EX 0 5 1 0 1\nEX 0 6 1 0 {v}\nXQ\n" for v in (1, -1))
        for n, expected in [(1, 13.321668491 + 2.43106515116j), (3, 13.323014896 + 2.42634905005j)]:
            plus, minus = antsolve.simulate(prefix + drives + "EN\n", subdivisions=n).results
            i = np.column_stack([[p.current for p in r.solution.ports] for r in (plus, minus)])
            y = 500 * i @ np.array([[1, 1], [1, -1]])
            np.testing.assert_allclose(y[0, 1], y[1, 0], rtol=1e-9)
            np.testing.assert_allclose([y[0, 1], y[1, 0]], expected, rtol=1e-9)

    def test_monopole_on_a_cube(self):
        # Secondary measurements, NEC-5 Validation Manual figs. 3.1.3–4, 1060 MHz.
        for position, measured_ms, tolerance in [("center", 18 + 29j, 12), ("corner", 13 + 12j, 4)]:
            deck = model(f"monopole-{position}").read_text()
            # Keep the 7.5 mm drive support when bisecting the monopole segments.
            fine = deck.replace("GW 1 8 ", "GW 1 16 ").replace(
                "EX 0 1 1 0 1", "EX 0 1 1 0 .5\nEX 0 1 2 0 .5"
            )
            results = []
            for segments, text in ((8, deck), (16, fine)):
                with self.assertWarnsRegex(antsolve.AccuracyWarning, "surface patch"):
                    result = antsolve.simulate(text).results[0]
                self.assertEqual(result.execution.model.wires[0].n, segments)
                solution = result.solution
                self.assertEqual(len(solution.ports), segments // 8)
                y_ms = 1000 * sum(p.current * p.voltage.conjugate() for p in solution.ports)
                self.assertLess(abs(y_ms - measured_ms), tolerance)
                results.append(y_ms)
            self.assertLess(abs(results[0] - results[1]), 1.0)
