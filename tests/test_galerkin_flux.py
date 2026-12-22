"""Geometry, field normalization and nested-box checks for doublet flux."""

import csv
from dataclasses import replace
from itertools import product
from math import pi
from pathlib import Path
import unittest

import numpy as np

from compatibility.validation.mesh.fixtures import cases
from experiments.galerkin import flux, observe, run
from experiments.galerkin.meshes import feeder
from antsolve.kernels import NEC2, Plan, fields


class DoubletFlux(unittest.TestCase):
    def test_faces_have_the_correct_apertures_and_normals(self):
        for spacing, upper in product((0.05, 0.10), (False, True)):
            model = feeder(1, spacing=spacing).model
            half = 0.5
            points, areas = flux.box(model, upper, half, 24)
            center = np.array([0, 0, 15 if upper else 1])
            holes = {(2, -1): 2, (0, -1): 1, (0, 1): 1} if upper else {(2, 1): 2}
            for axis, sign in product(range(3), (-1, 1)):
                weights = sign * areas[:, axis]
                inside = weights > 0
                np.testing.assert_allclose(points[inside, axis] - center[axis], sign * half)
                area = 4 * half**2 - holes.get((axis, sign), 0) * pi * 1e-6
                self.assertAlmostEqual(weights[inside].sum(), area, delta=1e-9)
            # Wrongly reusing the 10 cm holes at 5 cm can have the right area.
            for wire in model.wires:
                offset = points - wire.a
                d = np.subtract(wire.b, wire.a)
                t = np.clip((offset @ d) / (d @ d), 0, 1)
                self.assertGreater(
                    np.linalg.norm(offset - t[:, None] * d, axis=1).min(), wire.radius
                )

    def test_direct_integrals_against_tighter_backend_projection(self):
        p = Plan(feeder(1, spacing=0.05).model)
        g = p.geometry()
        abc = run.solve(p, g, "galerkin").currents["abc"]
        xyz = np.array([[0.006, 0.025, 14.65], [0.25, 0.027, 15.003], [0.04, -0.02, 1.2]])
        profile = replace(
            NEC2, romberg_tolerance=1e-8, field_scale=NEC2.eta / (4 * pi * NEC2.two_pi)
        )
        reference = fields(g, abc, xyz, profile=profile)
        for calculated, expected in zip(flux.project(g, [abc], xyz, 18), reference, strict=True):
            np.testing.assert_allclose(calculated[:, 0], expected, rtol=1e-8, atol=1e-10)

    def test_unpierced_cube_recovers_radiation(self):
        dipole = cases()["half"]
        wire = replace(dipole.wires[0], a=(0, 0, 0.75), b=(0, 0, 1.25))
        p = Plan(replace(dipole, wires=(wire,)))
        g = p.geometry()
        currents = [run.solve(p, g, m).currents["abc"] for m in ("center", "galerkin")]
        far = [1e6 * observe.metrics(p, g, abc=abc)["radiated_w"] for abc in currents]
        result = flux.outward(g, currents, flux.box(p.m, False, 0.7, 12), 18)
        np.testing.assert_allclose(result, far, rtol=1e-11)

    def test_upper_shell_with_opposing_strip_fluxes(self):
        p = Plan(feeder(1, spacing=0.05).model)
        g = p.geometry()
        abc = run.solve(p, g, "galerkin").currents["abc"]

        def flow(grid):
            return flux.outward(g, [abc], grid, 14)[0]

        inner, outer = (flow(flux.box(p.m, True, w, 12)) for w in (0.3, 0.5))
        line, arms = (flow(flux.strips(p.m, s, 0.3, 0.5, 12)) for s in ("upper_line", "arms"))
        self.assertLess(line, -4)
        self.assertGreater(arms, 4)
        self.assertAlmostEqual(outer - inner, line + arms, delta=2e-4)

    def test_fixed_count_moves_share_the_original_upper_box(self):
        evidence = Path(flux.__file__).with_name("evidence")
        with (evidence / "flux.csv").open() as f:
            original = {
                (r["method"], r["surface_order"], r["field_order"], r["half_side_m"]): float(
                    r["upper_uW"]
                )
                for r in csv.DictReader(f)
                if r["segments"] == "25"
            }
        with (evidence / "flux_moves.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 48)
        coarse = {}
        for row in rows:
            self.assertEqual(row["segments"], "25")
            key = row["move"], row["method"], row["half_side_m"]
            power = float(row["upper_uW"])
            orders = (row["surface_order"], row["field_order"])
            if key[0] == "uniform":
                self.assertAlmostEqual(power, original[(key[1], *orders, key[2])], delta=1e-9)
            if orders == ("16", "12"):
                coarse[key] = power
            else:
                self.assertEqual(orders, ("24", "18"))
                self.assertAlmostEqual(power, coarse[key], delta=1e-5)
        self.assertEqual(len(coarse), 24)

    def test_signed_bookkeeping_and_shell_closure(self):
        evidence = Path(flux.__file__).with_name("evidence") / "flux.csv"
        with evidence.open() as f:
            rows = list(csv.DictReader(f))
        keys = {}
        for row in rows:
            case = (int(row["factor"]), float(row["spacing_m"]))
            orders = (int(row["surface_order"]), int(row["field_order"]))
            half = float(row["half_side_m"])
            values = {k: float(v) for k, v in row.items() if k.endswith("_uW") and v}
            keys[case, row["method"], orders, half] = values
            total = values["radiated_uW"] - values["accepted_uW"]
            self.assertAlmostEqual(values["global_uW"], total, delta=2e-10)
            local = values["upper_uW"] + values["drive_uW"] + values["remainder_uW"]
            self.assertAlmostEqual(local, total, delta=2e-10)
            if half == flux.HALVES[0]:
                self.assertNotIn("drive_closure_uW", values)
            else:
                low = flux.HALVES[flux.HALVES.index(half) - 1]
                previous = keys[case, row["method"], orders, low]
                for name in ("drive", "upper"):
                    closure = values[f"{name}_uW"] - previous[f"{name}_uW"]
                    closure -= values[f"{name}_line_strip_uW"]
                    if name == "upper":
                        closure -= values["arm_strip_uW"]
                    self.assertAlmostEqual(closure, values[f"{name}_closure_uW"], delta=2e-10)
                    if orders == flux.ORDERS[-1]:
                        self.assertLess(abs(closure), 1e-7)
        self.assertEqual(len(rows), len(keys))
        self.assertEqual(
            set(keys), set(product(flux.CASES, flux.METHODS, flux.ORDERS, flux.HALVES))
        )
