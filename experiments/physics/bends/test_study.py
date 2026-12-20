"""Focused checks of the signed reduction and independent field probes."""

from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

from ...bends import facets, rwg, sectors, tables
from . import flux, model, study

EVIDENCE = Path(__file__).with_name("evidence")


class Projection(unittest.TestCase):
    def test_repeated_edge_span(self):
        mesh, _ = model.elbow(1, 8, 2)
        _, inc = rwg.edges(mesh.triangles)
        p = model.projection(inc, 8, 1)
        expected = sectors.projection(inc, 8, 1)
        self.assertEqual(p.shape, expected.shape)
        self.assertLess(abs(expected - p @ (p.T @ expected)).max(), 2e-15)
        # Unlike a change in vertex numbering, a radius change leaves all
        # signed edge coefficients and drive fields comparable.
        other, _ = model.elbow(1, 8, 2.05)
        np.testing.assert_array_equal(mesh.triangles, other.triangles)
        np.testing.assert_array_equal(mesh.drive, other.drive)
        with self.assertRaises(ValueError):
            model.projection(inc, 8, 4)

    def test_cross_weld_circulation(self):
        mesh, bands, cuts = model.fan(1, 8, 75)
        labels, inc = rwg.edges(mesh.triangles)
        # Discrete stream function. Set psi to zero on all open rims.
        psi = mesh.points[:, 1] / 0.0005
        start = np.roll(mesh.triangles, -1, axis=1)
        end = np.roll(mesh.triangles, -2, axis=1)
        psi[start[labels == 0]] = psi[end[labels == 0]] = 0
        expected = psi[end] - psi[start]
        edge = (inc.T @ expected.ravel()) / 2
        self.assertGreater(abs(expected.reshape(-1, 8, 2, 3)[cuts, :, 0, 2]).min(), 0.2)
        for width in (1, 2):
            p = model.projection(inc, 8, 1, bands < width)
            projected = p @ (p.T @ edge)
            out = (inc @ projected).reshape(-1, 3)
            np.testing.assert_allclose(out, expected, rtol=0, atol=2e-13)
            self.assertLess(abs(out.sum(axis=1)).max(), 2e-13)
            p0 = model.projection(inc, 8, 0, bands < width)
            self.assertGreater(abs(p0 @ (p0.T @ edge) - edge).max(), 0.5)

    def test_oriented_cuts(self):
        mesh, bands, cuts = model.fan(1, 8, 60)
        labels, inc = rwg.edges(mesh.triangles)
        # Each branch begins at a 3 mm ring. Positive currents leave the joint.
        ids = labels.reshape(-1, 8, 2, 3)[cuts, :, 0, 2]
        known = np.array([3 + 2j, 7j, -2])
        edge = np.zeros(inc.shape[1], complex)
        edge[abs(ids) - 1] = -np.sign(ids) * known[:, None] / 8
        c = rwg.Currents(1, 1, 0, len(edge), (inc @ edge).reshape(-1, 3))
        flows, q = model.junction(mesh, c, 8, cuts, 1)
        np.testing.assert_allclose(flows, known)
        self.assertAlmostEqual(-2j * np.pi * mesh.hz * q, known.sum())
        tri = mesh.points[mesh.triangles]
        axes = np.array(((1, 0, 0), (0.5, 0, np.sqrt(3) / 2), (-1, 0, 0)))
        rim = tri.reshape(-1, 8, 2, 3, 3)[cuts, :, 0, :2] - [0.01, 0, 0]
        np.testing.assert_allclose(np.einsum("avnd,ad->avn", rim, axes), 0.003)


class Potential(unittest.TestCase):
    def test_singular_vertex(self):
        xyz = np.eye(3)[[0, 1]] * 0.007
        tri = np.vstack((np.zeros(3), xyz))
        scalar, first = flux._static(tri[None], tri[:1])
        expected = 0.007 * np.sqrt(2) * np.arcsinh(1)
        self.assertAlmostEqual(scalar.item(), expected, places=15)
        np.testing.assert_allclose(
            first[0, 0], expected * 0.007 / 4 * np.array([1, 1, 0]), atol=1e-16
        )
        # A constant +x current has fluxes +a, -a, 0. Integrate the
        # singular dynamic potential independently along rays from 0.
        k = 6.3
        mesh = facets.Mesh(tri, np.array([[0, 1, 2]]), np.zeros((1, 3)))
        current = rwg.Currents(k, 1, 0, 0, np.array([[0.007, -0.007, 0]]))

        def radial(v):
            d = 0.007 * np.hypot(v, 1 - v)
            return 0.007**2 * np.expm1(-1j * k * d) / (-1j * k * d**2)

        value = quad(radial, 0, 1, complex_func=True)[0]
        got = flux.potentials(mesh, [current], tri[:1], 12)
        np.testing.assert_allclose(got[0, :, 0], [value, 0, 0, 0], rtol=2e-12, atol=1e-16)

    def test_displaced_triangle(self):
        tri = np.array([[[0.1, 0, 0], [0.3, 0.1, 0.02], [-0.1, 0.4, 0.07]]])
        points = np.array([[0.12, 0.05, 0.1], [0.5, 0.08, -0.2]])
        actual, moment = flux._static(tri, points)
        # Smooth disjoint geometry permits plain area integration.
        sample, w = flux._dynamic(tri, 50)
        offset = sample[0] - tri[0, 0]
        area = np.linalg.norm(np.cross(*np.diff(tri[0], axis=0))) / 2
        kernel = area * w / np.linalg.norm(sample - points[:, None], axis=2)
        np.testing.assert_allclose(actual[:, 0], kernel.sum(axis=1), rtol=1e-12)
        np.testing.assert_allclose(moment[:, 0], kernel @ offset, rtol=1e-12)

    def test_contour_and_tangential_traces(self):
        mesh, arc = model.elbow(1, 8, 2)
        system = study._solve(mesh, 10)
        modes, currents, _ = zip(*study._bends(8, arc, system))
        paths = flux.paths(arc, 8)
        f, v = flux.traces(mesh, currents, paths, 10, 4)
        self.assertEqual(f.shape, (8, 6))
        np.testing.assert_allclose(v.reshape(8, 4, -1).sum(axis=1), f, atol=3e-16, rtol=0)
        reverse = [p[::-1] for p in paths]
        backward, _ = flux.traces(mesh, currents, reverse, 10, 4)
        np.testing.assert_allclose(f, -backward, atol=3e-16, rtol=0)
        # Regenerate the smallest row group and compare the saved values.
        for i, row in enumerate(tables.read(EVIDENCE, "elbow")[:6]):
            self.assertEqual(str(modes[i]), row["m"])
            self.assertLess(abs(currents[i].z - tables.impedance(row)), 1e-7)
            self.assertAlmostEqual(1e6 * abs(f[:, i]).max(), float(row["flux_uv"]), delta=0.002)
            self.assertAlmostEqual(1e6 * abs(v[:, i]).max(), float(row["trace_uv"]), delta=0.002)


class Evidence(unittest.TestCase):
    def test_held_out_and_convergence(self):
        elbow = tables.read(EVIDENCE, "elbow")
        fan = tables.read(EVIDENCE, "fan")
        width = tables.read(EVIDENCE, "width")
        for row in elbow + fan + width:
            self.assertLess(float(row["residual"]), 1e-9)
            self.assertLess(float(row["power_rel"]), 1e-8)
            self.assertGreater(float(row["accepted_w"]), 0)
        for radius in ("2", "4"):
            rows = {
                r["m"]: r
                for r in elbow
                if r["sides"] == "12" and r["level"] == "2" and r["radius_mm"] == radius
            }
            self.assertLess(float(rows["local"]["flux_uv"]), float(rows["1"]["flux_uv"]) / 5)
            self.assertLess(float(rows["local"]["trace_uv"]), float(rows["1"]["trace_uv"]))
            self.assertLess(float(rows["local"]["flux_quad_uv"]), 0.01)
        for angle in ("60", "75"):
            rows = {
                r["free_mm"]: r
                for r in fan
                if r["level"] == "2" and r["m"] == "1" and r["angle_deg"] == angle
            }
            for key in ("main_delta_ua", "short_delta_ua"):
                self.assertLess(float(rows["3"][key]), float(rows["1.5"][key]) / 9)
        for row in fan:
            self.assertLess(float(row["continuity_a"]), 1e-15)
            self.assertGreater(float(row["net_ua"]), 70)
        extra = {r["margin_mm"]: r for r in width if r["core_m"] == "3"}
        self.assertLess(float(extra["5"]["flux_delta_uv"]), 2)
        self.assertGreater(float(extra["0"]["flux_delta_uv"]), 100)
        for row in tables.read(EVIDENCE, "sensitivity"):
            if row["step_mm"] == "0.025":
                self.assertLess(float(row["fd_delta"]), 2e-6)
                self.assertLess(float(row["step_change"]), 1e-5)


if __name__ == "__main__":
    unittest.main()
