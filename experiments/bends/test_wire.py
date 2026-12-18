"""Geometry, measurement and saved evidence checks for rounded-wire controls."""

import csv
from math import dist, pi, sin
from pathlib import Path
import unittest

import numpy as np

from experiments.bends import wire
from experiments.galerkin import run
from necneo.kernels import NEC2, Plan


def archive(name):
    with (Path(__file__).parent / "evidence" / name).open(newline="") as f:
        return [
            {k: v if k in ("case", "method", "grade") else float(v) for k, v in row.items()}
            for row in csv.DictReader(f)
        ]


class WireTests(unittest.TestCase):
    def test_path_and_fixed_drive(self):
        def turn(r, n):
            return 2 * n * r * sin(pi / (4 * n))

        for mesh in {m for m, _, _ in wire.cases()}:
            offset = 0.001 * mesh.arm_m
            model = mesh.model(offset)
            r = mesh.radius_mm / 1000
            arm = mesh.arm_m + offset
            wires = model.wires
            self.assertTrue(all(w.radius == 0.001 and w.n >= 1 for w in wires))
            self.assertTrue(all(w.b == next_w.a for w, next_w in zip(wires, wires[1:])))
            self.assertEqual(len(set(w.a for w in wires) | {wires[-1].b}), len(wires) + 1)
            port = wires[model.sources[0][0] - 1]
            self.assertEqual(port.n, mesh.drive)
            self.assertEqual(
                model.sources, tuple((port.tag, i + 1, 1 / mesh.drive) for i in range(mesh.drive))
            )
            if mesh.case == "bend":
                self.assertEqual((wires[0].a, wires[-1].b), ((0, 0, -arm), (arm, 0, 0)))
                self.assertEqual((port.a, port.b), ((0, 0, -0.050), (0, 0, -0.025)))
                total = 2 * (arm - r) + turn(r, mesh.chords)
            else:
                self.assertEqual((wires[0].a, wires[-1].b), ((-arm, -0.025, 15), (arm, 0.025, 15)))
                self.assertEqual((port.a, port.b), ((0, -0.020, 1), (0, 0.020, 1)))
                total = (
                    2 * arm
                    + 28
                    + 0.05
                    - 4 * (r + 0.005)
                    + 2 * (turn(r, mesh.chords) + turn(0.005, mesh.lower))
                )
            self.assertAlmostEqual(sum(dist(w.a, w.b) for w in wires), total, places=11)

    def test_direct_field_and_port_work(self):
        # Numerical line integrals of the complex current on each segment.
        x, w = np.polynomial.legendre.leggauss(16)
        for case in ("bend", "doublet"):
            mesh = wire.Mesh(case, factor=1)
            p = Plan(mesh.model())
            g = p.geometry()
            sol = run.solve(p, g, "galerkin")
            abc = [v.numpy()[:, None] for v in sol.currents["abc"]]
            s = g.length.numpy()[:, None] * x / 2
            k = NEC2.two_pi
            a, b, c = abc
            current = a + b * np.sin(k * s) + c * np.cos(k * s)
            port = p.voltage.numpy().conj() @ (current @ w / 2)
            row = wire.measure(mesh)
            self.assertAlmostEqual(abs(1 / port - complex(row["r_ohm"], row["x_ohm"])), 0, places=6)
            self.assertAlmostEqual(row["accepted_w"], port.real / 2, places=12)
            self.assertLess(abs(row["defect_pp"]), 0.001)
            direction = g.direction.numpy()
            points = g.center.numpy()[:, None, :] + s[..., None] * direction[:, None, :]
            u = np.sqrt(0.5)
            rays = (
                ((0, 1, 0), (0, 0, -1), (-1, 0, 0), "90"),
                ((u, 0, u), (u, 0, -u), (0, 1, 0), "45"),
            )
            for n, theta, phi, deg in rays:
                moment = (current * np.exp(1j * k * (points @ n))) @ w * g.length.numpy() / 2
                field = -1j * NEC2.eta * k / (4 * pi) * (moment @ direction)
                for axis, vec in (("theta", theta), ("phi", phi)):
                    key = f"{axis}{deg}"
                    observed = complex(row[key + "_real_v"], row[key + "_imag_v"])
                    np.testing.assert_allclose(observed, field @ vec, atol=5e-10, rtol=1e-7)

    def test_archive(self):
        rows = archive("wire.csv")
        for v, (mesh, method, fine) in zip(rows, wire.cases(), strict=True):
            self.assertEqual(
                (v["case"], v["method"], v["source_order"]), (mesh.case, method, 12 if fine else 8)
            )
            self.assertEqual(v["segments"], mesh.model().n)
            self.assertLess(abs(v["radiated_w"] - v["radiated12_w"]), 1e-10 * v["accepted_w"])
            if method == "galerkin" and mesh.chords <= 16:
                self.assertLess(abs(v["defect_pp"]), 0.001)
                self.assertLess(v["solve_rel"], 1e-9)
                self.assertLess(v["asymmetry"], 1e-8)
        # The stress case hides local oscillation behind a steady work port.
        stress = {
            v["chords"]: v
            for v in rows
            if v["case"] == "bend"
            and v["method"] == "galerkin"
            and v["radius_mm"] == 2
            and v["source_order"] == 8
            and v["grade"] == "uniform"
        }
        self.assertGreater(stress[40]["arc_peak_a"], 10 * stress[16]["arc_peak_a"])
        self.assertGreater(stress[40]["condition"], 1e12)
        for key in ("r_ohm", "x_ohm"):
            self.assertLess(abs(stress[40][key] - stress[16][key]), 0.001)

    def test_saved_slopes(self):
        rows = archive("wire_slopes.csv")
        for v in rows:
            self.assertIn(v["step_m"] / v["arm_m"], (0.001, 0.0005))
            for key in ("r", "x"):
                numerator = v[f"high_{key}_ohm"] - v[f"low_{key}_ohm"]
                self.assertAlmostEqual(v[f"d{key}_ohm_m"], numerator / (2 * v["step_m"]), places=6)
        for case in ("bend", "doublet"):
            values = [
                v
                for v in rows
                if v["case"] == case and v["method"] == "galerkin" and v["drive"] == 6
            ]
            self.assertEqual(len(values), 4)
            self.assertEqual({v["factor"] for v in values}, {4, 8})


if __name__ == "__main__":
    unittest.main()
