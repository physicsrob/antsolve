"""Verify signs, physical units and localization of the tangential-field checks."""

import csv
from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np


@unittest.skipUnless(find_spec("scipy"), "surface controls require SciPy")
class ProjectionChecks(unittest.TestCase):
    def test_known_fields_on_inner_and_outer_sides(self):
        from experiments.bends import boundary, geometry

        # h=1-q cos(phi), E_t is a constant-angle trapezoid over the three
        # panels of the elbow and E_az=1/h. Both are in the projected space.
        q = 0.5
        tube = geometry.bend(radius=geometry.A / q)
        idx = np.flatnonzero(tube.section == 6)
        length = tube.length[idx[0]]
        u = np.array([0.0, 1.0, 1.0, 0.0])
        e = np.zeros((tube.n, 3, 3), complex)
        e[idx, 0, 0] = length / 6 * (2 * u[:-1] + u[1:])
        e[idx, 1, 0] = length / 6 * (u[:-1] + 2 * u[1:])
        e[idx, :2, 1] = -q * e[idx, :2, 0] / 2
        mean = 1 / np.sqrt(1 - q * q)
        e[idx, 2, 0] = 1j * length * mean
        e[idx, 2, 1] = 1j * length * (mean - 1) / q
        np.testing.assert_allclose(
            boundary.project(tube, e, 6, 1), np.sqrt([5 / 9, mean]), rtol=1e-13
        )

    def test_signed_voltage_against_axisymmetric_torus(self):
        from experiments.bends import boundary, geometry, loop, surface

        radius = 0.002
        pairs = surface.integrate(geometry.ring(radius), m=3, order=10)
        sol = surface.solve(pairs, m=1)
        e = boundary.moments(pairs.tube, [sol], pairs.m, order=pairs.order)[0]
        voltage = e[:, :2, :].sum(axis=(0, 1))
        coeff = sol.axial[0, 0, :2]
        direct = 1 - loop.probe_operator(radius, 1) @ coeff
        basis = np.cos(np.outer(np.arange(4), np.linspace(0, np.pi, 17))) / 16
        basis[:, [0, -1]] *= 0.5
        np.testing.assert_allclose(voltage[[0, 1, 3, 5]], basis @ direct, atol=1e-8)
        self.assertGreater(abs(voltage[3]), 0.05)
        self.assertLess(np.max(abs(voltage[2::2])), 1e-10)

    def test_galerkin_cancellation_and_tests_outside_the_space(self):
        from experiments.bends import boundary, geometry, surface

        tube = geometry.bend()
        pairs = surface.integrate(tube, m=2)
        sol = surface.solve(pairs, m=1)
        e = boundary.moments(pairs.tube, [sol], pairs.m, order=pairs.order)[0]
        self.assertLess(max(boundary.project(tube, e[:, :, :3], 6, 1)), 1e-8)
        coarse = boundary.project(tube, e, 6, 1)
        self.assertGreater(np.hypot(*coarse), 0.2)
        # Resolve more moments of the same current on a finer, tapered mesh.
        fine = geometry.bend(level=2)
        probes = surface.integrate(fine, m=2)
        frozen = boundary._restrict(sol, fine)
        np.testing.assert_allclose(frozen.axial[:-1, 1], frozen.axial[1:, 0], atol=1e-13)
        ef = boundary.moments(probes.tube, [frozen], probes.m)[0]
        np.testing.assert_allclose(boundary.project(fine, ef, 6, 2), coarse, atol=1e-7)
        self.assertGreater(np.hypot(*boundary.project(fine, ef, 6, 1)), 1.0)

    def test_rectangular_integrals_on_overlapping_panels(self):
        from experiments.bends import boundary, geometry, surface

        tube = geometry.bend(radius=0.002)
        fine = boundary._split(tube, {3: 4, 6: 8}, grade=True)
        sources = surface.integrate(tube, m=1, order=10)
        sol = surface.solve(sources)
        # Same physical source on either partition. Rectangular self-panel
        # overlap includes intervals less than 1/100 of a trial panel.
        separate = boundary.moments(fine, [sol], 2, order=10)[0]
        split = boundary._restrict(sol, fine)
        common = boundary.moments(fine, [split], 2, order=10)[0]
        np.testing.assert_allclose(separate, common, rtol=1e-8, atol=5e-10)
        # Exactly coincident test and source cuts also agree with the
        # original reciprocal matrix orientation.
        _, blocks = next(surface._cross_rows(tube, tube, 1, order=10))
        np.testing.assert_allclose(
            blocks[np.tril_indices(tube.n)], sources.blocks, rtol=1e-13, atol=1e-16
        )

    def test_small_overlapping_panels_against_static_antiderivative(self):
        from experiments.bends import boundary, geometry, surface

        # Only integrate the 1/(4 pi R) kernel. No zero-frequency system solve.
        tube = geometry.straight(n=4, parts=1, hz=0.0)
        fine = boundary._split(tube, {1: 16}, grade=True)
        _, blocks = next(surface._cross_rows(fine, tube, 0, order=10))
        # The two ring angles enter via their difference, and the source
        # integral along the axis is elementary. Grade both remaining axes.
        node, w = np.polynomial.legendre.leggauss(96)
        u = (node + 1) / 2
        w = 2 * w * u**3
        chord = 2 * tube.a * np.sin(np.pi * u**4 / 2)
        j = np.flatnonzero(tube.drive)[0]
        source = tube.length[j]
        for i in np.flatnonzero(fine.drive)[:2]:
            x = fine.origin[i, 2] - tube.origin[j, 2] + fine.length[i] * u[:, None] ** 4
            potential = np.arcsinh(x / chord) + np.arcsinh((source - x) / chord)
            exact = fine.length[i] * (w @ potential @ w) / (4 * np.pi)
            # Three vector shapes plus the bubble precede the scalar block.
            actual = blocks[i, j, 16]
            np.testing.assert_allclose(actual, exact, rtol=2e-8, atol=0)

    def test_log_coefficient_against_exact_static_field(self):
        from types import SimpleNamespace

        from scipy import special

        from experiments.bends import boundary, geometry, surface

        tube = geometry.straight(n=4, parts=2)
        idx = np.flatnonzero(tube.drive)
        h = tube.length[idx[0]]
        # A unit rooftop. Its divergence is +1 then -1 divided by 2 pi a h.
        axial = np.zeros((tube.n, 2, 1))
        axial[idx[0], 1] = 1
        axial[idx[1], 0] = 1
        sol = SimpleNamespace(
            tube=tube, axial=axial, hoop=np.zeros((tube.n, 1)), bubble=np.zeros(tube.n)
        )
        coeff = boundary.log_scale(sol)[idx[0]]

        def ring(z):
            span = np.hypot(z, 2 * tube.a)
            return special.ellipkm1((z / span) ** 2) / (2 * np.pi**2 * span)

        # Differentiate the two static intervals using their endpoints.
        # The remainder of exp(-jkr)/r has no such divergent derivative.
        def field(z):
            slope = (ring(z + h) - 2 * ring(z) + ring(z - h)) / h
            return slope * surface.ETA / tube.k

        near, far = tube.a * np.array([1e-5, 1e-3])
        measured = abs(field(near) - field(far)) / np.log(far / near)
        np.testing.assert_allclose(coeff, measured, rtol=1e-6)

    def test_straight_sheet_angular_null(self):
        from experiments.bends import boundary, geometry, surface

        pairs = surface.integrate(geometry.straight(6, 3), m=3)
        sol = surface.solve(pairs, m=0)
        e = boundary.moments(pairs.tube, [sol], pairs.m, order=pairs.order)[0]
        self.assertLess(np.max(abs(e[:, 2])), 1e-12)
        self.assertLess(np.max(abs(e[:, :2, 1:])), 1e-12)


class BoundaryEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).parent / "evidence/boundary.csv"
        with path.open(encoding="utf-8") as stream:
            cls.rows = list(csv.DictReader(stream))

    def test_projection_on_nested_spaces_cannot_decrease(self):
        self.assertEqual(len(self.rows), 800)
        groups = {}
        for row in self.rows:
            key = tuple(
                row[k] for k in ("case", "radius_mm", "level", "local", "order", "m", "patch")
            )
            v = [float(row[k]) for k in ("axial_v_m", "hoop_v_m", "combined_v_m")]
            self.assertAlmostEqual(np.hypot(*v[:2]), v[-1], places=12)
            self.assertGreater(int(row["test_m"]), int(row["m"]))
            groups.setdefault(key, {})[int(row["test_level"])] = v
        for levels in groups.values():
            table = np.array([levels[k] for k in sorted(levels)])
            self.assertTrue(np.all(np.diff(table, axis=0) >= -1e-11))

    def test_coarse_tests_can_understate_the_bound(self):
        rows = {
            int(row["test_level"]): float(row["combined_v_m"])
            for row in self.rows
            if row["case"] == "bend"
            and row["radius_mm"] == "10"
            and row["patch"] == "elbow"
            and row["level"] == "2"
            and row["order"] == "8"
            and row["m"] == "3"
        }
        self.assertLess(rows[1], 3e-4)
        self.assertGreater(rows[128], 0.78)

    def test_joint_and_local_refinements(self):
        table = Path(__file__).parent / "evidence/boundary_jumps.csv"
        with table.open(encoding="utf-8") as stream:
            data = {
                (row["local"], row["patch"], row["order"]): row for row in csv.DictReader(stream)
            }
        self.assertEqual(len(data), 30)
        for local in ("none", "upper", "lower", "drive", "base"):
            for order in ("8", "12"):
                self.assertEqual(
                    data[local, "lower", order]["end_v_m"], data[local, "drive", order]["start_v_m"]
                )
            for patch in ("upper", "lower", "drive"):
                for field in ("start_v_m", "end_v_m", "max_interior_v_m"):
                    x, y = [float(data[local, patch, q][field]) for q in ("8", "12")]
                    self.assertLess(abs(x - y), 1e-5)
        lower = {
            loc: float(data[loc, "lower", "8"]["end_v_m"]) for loc in ("none", "lower", "drive")
        }
        self.assertGreater(lower["lower"], 2 * lower["none"])
        self.assertLess(lower["drive"], 0.3 * lower["none"])

    def test_location_and_refinement_are_distinct_questions(self):
        for m in ("1", "2"):
            data = {
                r["local"]: r
                for r in self.rows
                if r["case"] == "doublet"
                and r["level"] == "2"
                and r["patch"] == "lower"
                and r["test_level"] == "128"
                and r["m"] == m
            }
            self.assertEqual(len(data), 5)
            self.assertEqual(data["upper"]["panels"], data["lower"]["panels"])
            self.assertLess(int(data["drive"]["panels"]), int(data["lower"]["panels"]))
            bound = {k: float(r["combined_v_m"]) for k, r in data.items()}
            self.assertLess(bound["drive"], 0.55 * bound["lower"])
            self.assertLess(bound["base"], 0.55 * bound["none"])
            z = {k: complex(float(r["r_ohm"]), float(r["x_ohm"])) for k, r in data.items()}
            self.assertLess(max(abs(zi - z["none"]) for zi in z.values()), 4e-4)
