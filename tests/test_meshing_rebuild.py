"""The holdout mesh reader is independent of native meshing and batched readout."""

from dataclasses import replace
import math
import unittest
from unittest.mock import patch

import numpy as np

from experiments.design.problems import PROBLEMS
from experiments.design.results import on_mesh, rows
from experiments.meshing.rebuild import _vertices, rebuild
from necneo.design import Point, Voltage, wire
from necneo.kernels import NEC2


class RebuildTests(unittest.TestCase):
    def test_cut_position_and_reversal(self):
        a, b = (0.0, 1.0, 2.0), (1.0, 1.0, 3.0)
        moved = list(_vertices(a, b, 4, True))
        np.testing.assert_allclose([p[0] for p in moved], [0.0, 0.3, 0.5, 0.7, 1.0])
        for n in (1, 2, 5, 21):
            cuts = list(_vertices(a, b, n, True))
            self.assertIs(cuts[0], a)
            self.assertIs(cuts[-1], b)
            self.assertEqual(len(cuts), n + 1)
            self.assertTrue((np.diff([p[0] for p in cuts]) > 0).all())
            np.testing.assert_allclose(
                cuts, list(_vertices(b, a, n, True))[::-1], atol=1e-15, rtol=0
            )

    @patch("experiments.meshing.rebuild.Plan")
    def test_terminal_orientation_same_count_and_power(self, plan):
        a, b = Point(0, 0, 2), Point(1, 0, 2)
        routes = {
            "a": wire(a, Point(0, 4, 2), radius=0.001),
            "b": wire(b, Point(1, 4, 2), radius=0.001),
        }
        voltage = Voltage(a, b, peak_v=-2 + 4j)
        sample = replace(
            PROBLEMS[0], layout=lambda: (routes, voltage), counts={"a": (2,), "b": (2,)}
        )
        # The two driven centers carry distinct currents. Total power is
        # 0.5 Re[(-1+2j) conj((1+2j)+(1+4j))] = 5 W.
        fake = plan.return_value
        fake.profile = NEC2
        fake.feeds = [0, 1]
        currents = np.array([1 + 2j, 1 + 4j] + [0j] * 8)
        fake.solve.return_value = ((currents, 0, 0),)
        fake.field.return_value = (np.array(3j), np.array(4))
        for shifted in (False, True):
            result = rebuild(sample, (), 2, 2, shifted=shifted)
            model = plan.call_args.args[0]
            drive = model.wires[0]
            self.assertEqual((model.n, drive.n, model.f), (10, 2, 299.792458))
            self.assertEqual((drive.a, drive.b), ((0, 0, 2), (1, 0, 2)))
            self.assertEqual(model.sources, ((1, 1, -1 + 2j), (1, 2, -1 + 2j)))
            for left, right in zip(model.wires[1:5], model.wires[5:], strict=True):
                self.assertEqual(left.b[1:], right.b[1:])
            self.assertAlmostEqual(model.wires[1].b[1], 1.2 if shifted else 1.0)
            self.assertEqual(result.accepted_power_w, (5.0,))
            self.assertEqual(result.impedance_ohm, ((-2 + 4j) / (1 + 3j),))
            self.assertAlmostEqual(result.gain[0], NEC2.two_pi * 5 / NEC2.eta)

    def test_integer_counts_required(self):
        p = PROBLEMS[0]
        for factor, parts in ((0, 1), (1, False), (1.5, 1)):
            with self.assertRaisesRegex(ValueError, "positive integer"):
                rebuild(p, p.start, factor, parts)
        no_lower = replace(p, counts={"lower": (0,), "upper": (10,)})
        with self.assertRaisesRegex(ValueError, "positive integer"):
            rebuild(no_lower, p.start, 1, 1)

    def test_uniform_control_vs_archived_dipole_yagi_and_ground_sweep(self):
        frozen = rows("transfer.csv")
        for problem in PROBLEMS:
            for factor, parts in ((1, 1), (2, 2)):
                with self.subTest(problem=problem.name, factor=factor):
                    reference = on_mesh(frozen, factor, parts, problem.name)
                    samples = [r for r in reference if r["step"] == "0"]
                    m = rebuild(problem, problem.start, factor, parts)
                    z = [complex(float(r["R_ohm"]), float(r["X_ohm"])) for r in samples]
                    p = [float(r["accepted_W"]) for r in samples]
                    np.testing.assert_allclose(m.impedance_ohm, z, rtol=1e-7)
                    np.testing.assert_allclose(m.accepted_power_w, p, rtol=1e-7)
                    if problem.direction is None:
                        self.assertAlmostEqual(10 * math.log10(m.gain[0]), 2.18, delta=0.01)
                    else:
                        gain = [float(r["metric"]) for r in samples]
                        np.testing.assert_allclose(m.gain, gain, rtol=1e-7)
