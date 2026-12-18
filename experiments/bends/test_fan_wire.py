"""Topology, physical signs and controls for the three-way wire comparison."""

from dataclasses import replace
from math import dist, pi
from pathlib import Path
import unittest

import numpy as np

from experiments.bends import fan_wire, tables
from experiments.galerkin import observe, run
from necneo.kernels import NEC2, Plan


class FanWireTests(unittest.TestCase):
    def test_nodes_and_drive(self):
        for level, grade, shoulder, drive, _, _ in fan_wire.cases():
            model = fan_wire.model(level, grade, shoulder, drive)
            self.assertEqual(model.n, 36 * level + 2 * shoulder + drive)
            self.assertTrue(all(w.radius == 0.0005 for w in model.wires))
            self.assertAlmostEqual(sum(dist(w.a, w.b) for w in model.wires), 0.730, places=12)
            self.assertEqual(model.sources, tuple((1, i + 1, 1 / drive) for i in range(drive)))
            self.assertEqual((model.wires[1].a, model.wires[1].b), ((-0.005, 0, 0), (0.005, 0, 0)))
            for x in (-0.01, 0.01):
                incident = [w for w in model.wires if (x, 0.0, 0.0) in (w.a, w.b)]
                self.assertEqual(len(incident), 3)
                if grade != "uniform":
                    for arm in [w for w in incident if 2 <= w.tag <= 5]:
                        self.assertAlmostEqual(dist(arm.a, arm.b), 0.0015, places=14)

    def test_signed_currents_after_reordering_and_reversing_passive_wires(self):
        # Read each physical endpoint directly from A+B sin(ks)+C cos(ks).
        canonical = fan_wire.model(1, "graded", 2, 2)
        wires = tuple(
            w if w.tag == 1 else replace(w, a=w.b, b=w.a) for w in reversed(canonical.wires)
        )
        p = Plan(replace(canonical, wires=wires))
        g = p.geometry()
        for method in ("center", "galerkin"):
            expected = fan_wire.measure(1, "graded", 2, 2, method)
            sol = run.solve(p, g, method)
            measured = observe.metrics(p, g, **sol.currents, phi90=pi / 2)
            for name in ("r_ohm", "x_ohm", "phi90_real_v", "phi90_imag_v"):
                self.assertAlmostEqual(expected[name], measured[name], delta=1.0e-8)
            a, b, c = sol.currents["abc"]
            for name, tag, s in [("main", 4, 1), ("branch", 5, 1), ("bridge", 7, -1)]:
                i = np.flatnonzero(p.tags == tag)[-1 if s == 1 else 0]
                arg = s * NEC2.two_pi * g.length[i] / 2
                endpoint = -s * (a[i] + b[i] * arg.sin() + c[i] * arg.cos())
                saved = complex(expected[f"{name}_real_a"], expected[f"{name}_imag_a"])
                self.assertLess(abs(endpoint.item() - saved), 1.0e-11)

    def test_archive(self):
        entries = tables.read(Path(__file__).parent / "evidence", "fan_wire")
        base = {}
        for row, case in zip(entries, fan_wire.cases(), strict=True):
            level, grade, shoulder, drive, method, fine = case
            key = (level, grade, shoulder, drive, method)
            self.assertEqual(
                (
                    int(row["level"]),
                    row["grade"],
                    int(row["shoulder"]),
                    int(row["drive"]),
                    row["method"],
                ),
                key,
            )
            for field in ("kcl_left_a", "kcl_right_a", "mirror_error_a"):
                self.assertLess(float(row[field]), 1e-11)
            a = sum(
                complex(float(row[k + "_real_a"]), float(row[k + "_imag_a"]))
                for k in ("main", "branch", "bridge")
            )
            self.assertLess(abs(a), 1.0e-11)
            self.assertAlmostEqual(
                float(row["radiated_w"]), float(row["radiated12_w"]), delta=1e-13
            )
            self.assertLess(float(row["solve_rel"]), 1e-10)
            if method == "galerkin":
                self.assertLess(abs(float(row["defect_pp"])), 0.001)
            if fine:
                self.assertLess(abs(tables.impedance(row) - base[key]), 1e-7)
            else:
                base[key] = tables.impedance(row)
        for method in ("center", "galerkin"):
            for first, last in [((1, 4), (8, 4)), ((4, 1), (4, 8))]:
                dz = abs(base[(2, "graded", *first, method)] - base[(2, "graded", *last, method)])
                if method == "center":
                    self.assertGreater(dz, 10.0)
                else:
                    self.assertLess(dz, 0.002)
