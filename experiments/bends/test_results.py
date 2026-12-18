"""Check evidence for independent refinement and the reserved prediction."""

from importlib.util import find_spec
import unittest

import numpy as np

from .tables import EVIDENCE, impedance, read


def rows(table, **key):
    return [r for r in read(EVIDENCE, table) if all(r[k] == str(v) for k, v in key.items())]


def get(table, **key):
    (row,) = rows(table, **key)
    return row


class Refinement(unittest.TestCase):
    def test_controls(self):
        rings = rows("torus")
        self.assertEqual(len(rings), 54)
        for r in rings:
            self.assertLess(float(r["di_rel"]), 1e-8)
            self.assertLess(float(r["de_rel"]), 1e-8)
            self.assertLess(float(r["dz_ohm"]), 1e-7)
            self.assertLess(float(r["max_hoop_a"]), 1e-11)
        for r in rows("straight", degree=1):
            self.assertLess(float(r["dz_pwl_ohm"]), 1e-6)
        for name in ("dipole", "pair"):
            series = rows("straight", degree=2, m=0, case=name)
            gaps = [float(r["dz_axis_ohm"]) for r in series]
            self.assertGreater(gaps[0], 0.05)
            self.assertLess(gaps[-1], 0.0025)
            self.assertTrue((np.diff(gaps) < 0).all())
        s = rows("straight", case="pair", degree=2, count=96)
        a, b, c = map(impedance, s)
        self.assertGreater((a - c).imag, 0.165)
        self.assertLess(abs(b - c), 0.0006)

    def test_integration_and_power(self):
        for row in rows("surface") + rows("reserved_surface"):
            self.assertLess(float(row["residual"]), 2e-9)
            self.assertLess(float(row["work_error"]), 1e-9)
            self.assertLess(abs(float(row["defect_pp"])), 1e-7)
            self.assertGreater(float(row["accepted_w"]), 0.0)
        for r in rows("surface", study="integration", order=8):
            other = get(
                "surface",
                study="integration",
                order=12,
                case=r["case"],
                radius_mm=r["radius_mm"],
                m=r["m"],
            )
            self.assertLess(abs(impedance(r) - impedance(other)), 1e-6)
        for record in rows("sphere"):
            self.assertLess(float(record["delta_rel"]), 1e-12)
            self.assertLess(float(record["max_component_delta_v"]), 1e-12)
        for f in rows("flux", cut_order=18):
            other = get(
                "flux",
                **{
                    k: f[k]
                    for k in ("case", "level", "study", "radius_mm", "half_m", "region", "m")
                },
                cut_order=12,
            )
            self.assertAlmostEqual(float(f["error_w"]), float(other["error_w"]), delta=1e-13)

    def test_reserved_shift_and_absolute_change(self):
        corrections = []
        absolute = []
        for q in (1, 2, 3, 4):
            r = rows("reserved_surface", level=q)
            a, b, c, *higher = map(impedance, r)
            self.assertEqual(len(higher), int(q < 3))
            if higher:
                self.assertLess(abs(higher[0] - c), 2e-6)
            else:
                self.assertLess(abs(b - c) / abs(a - c), 0.05)
                self.assertLess(float(r[1]["pattern_rel"]) / float(r[0]["pattern_rel"]), 0.05)
            ratio = float(get("reserved_turns", level=q, m=2, turn=1)["ratio"])
            self.assertLess(1.70, ratio)
            self.assertLess(ratio, 2.35)
            corrections.append(c - a)
            absolute.append(c)
        shift = abs(corrections[-1])
        self.assertGreater(shift, 0.05)
        self.assertLess(abs(absolute[-1] - absolute[-2]), shift / 4)
        self.assertLess(abs(corrections[-1] - corrections[-2]), 0.002 * shift)

    def test_angular_contribution_is_reciprocal(self):
        for r in rows("regions", region="all"):
            z = complex(float(r["r_full_ohm"]), float(r["x_full_ohm"]))
            z0 = complex(float(r["r0_ohm"]), float(r["x0_ohm"]))
            delta = complex(float(r["reaction_dr_ohm"]), float(r["reaction_dx_ohm"]))
            self.assertLess(abs(delta - (z - z0)), 1e-7)
        for q in (2, 3, 4):
            data = rows("regions", level=q, case="doublet")
            dx = {r["region"]: float(r["restricted_dx_ohm"]) for r in data}
            self.assertLess(dx["upper"], -0.035)
            self.assertGreater(dx["drive"], 0.036)
            self.assertLess(abs(dx["both_ends"]), 0.002)
            self.assertLess(abs(dx["lines"] - dx["all"]), 0.002)

    def test_gradient_difference_steps(self):
        for case in ("bend", "doublet"):
            for q in (2, 4):
                records = rows("derivatives", case=case, level=q)
                self.assertEqual(len(records), 4)
                differences = np.array([float(r["gap_ohm_m"]) for r in records])
                self.assertTrue((differences[1:] < 0.3 * differences[:-1]).all())
                self.assertLess(differences[-1], 0.001)
                for r in records[:2]:
                    other = get(
                        "slopes", case=case, level=q, study="base", m=r["m"], step_m=r["step_m"]
                    )
                    for k in ("dr_ohm_m", "dx_ohm_m"):
                        self.assertAlmostEqual(float(r["fd_" + k]), float(other[k]), delta=2e-5)

    def test_arm_interchange(self):
        for r in rows("common"):

            def current(prefix):
                return complex(float(r[prefix + "_real_a"]), float(r[prefix + "_imag_a"]))

            back = complex(float(r["reversed_r_ohm"]), float(r["reversed_x_ohm"]))
            self.assertLess(abs(back - impedance(r)), 1e-7)
            self.assertLess(abs(current("cm8") + current("reversed_cm8")), 1e-12)
            self.assertLess(abs(current("dm8") - current("reversed_dm8")), 1e-12)
            self.assertLess(float(r["mirror_pattern_rel"]), 1e-10)
            d = float(r["exchange_m"])
            ratio = float(r["cm_dm_ratio"])
            if d == 0:
                self.assertLess(ratio, 1e-9)
            else:
                self.assertGreater(ratio / d, 0.23)
                self.assertLess(ratio / d, 0.25)

    def test_filament_power(self):
        coarse = rows("wire_flux", face_order=16)
        fine = rows("wire_flux", face_order=20)
        self.assertEqual(len(coarse), 36)
        for a, b in zip(coarse, fine, strict=True):
            self.assertAlmostEqual(float(a["error_w"]), float(b["error_w"]), delta=1e-11)
        for r in rows("patterns", model="galerkin_all"):
            self.assertLess(float(r["pattern_rel"]), 0.00004)


class PolygonRadius(unittest.TestCase):
    def test_fixed_octagon(self):
        for q in (1, 2):
            series = rows("strips", level=q)
            self.assertEqual(len(series), 4 if q == 1 else 3)
            base = get(
                "rwg_line", level=q, sides=8, diagonal="plain", exchange_m=0, m="full", order=12
            )
            self.assertAlmostEqual(impedance(series[0]), impedance(base), delta=1e-7)
            for n, r in enumerate(series, 1):
                self.assertEqual(int(r["strips"]), n)
                self.assertEqual(int(r["edges"]), n * int(base["unknowns"]))
                self.assertLess(float(r["residual"]), 1e-9)
                self.assertAlmostEqual(
                    impedance(r) - impedance(base),
                    complex(float(r["dr_ohm"]), float(r["dx_ohm"])),
                    delta=1e-7,
                )
                if n < 3:
                    self.assertAlmostEqual(float(r["predicted_dx_ohm"]), 0.0, delta=1e-7)
                if n == 3:
                    self.assertGreater(float(r["predicted_dx_ohm"]), 0.25)
        # The first axial grid contradicts the static ordering.
        for table in ("strips", "strip_integration"):
            seq = rows(table, level=1)
            a, b, c = map(impedance, seq[:3])
            self.assertGreater((b - a).imag, 0.5)
            self.assertGreater(abs((b - a).imag), abs((c - b).imag))
        fine = get("strip_integration", level=1, strips=1)
        other = get(
            "rwg_line", level=1, sides=8, diagonal="plain", exchange_m=0, m="full", order=20
        )
        self.assertAlmostEqual(impedance(fine), impedance(other), delta=1e-7)

    @unittest.skipUnless(find_spec("scipy"), "cross-section control needs SciPy")
    def test_polygon_radius(self):
        from scipy.integrate import quad

        from . import radius

        for n in (4, 8, 12, 16, 32):
            # The exterior Schwarz-Christoffel derivative at unit capacity
            # has magnitude |1 - exp(-i*n*theta)|^(2/n) along the circle.
            side, _ = quad(
                lambda theta: (2 * np.sin(n * theta / 2)) ** (2 / n),
                0,
                2 * np.pi / n,
                epsabs=1e-13,
                epsrel=1e-13,
            )
            self.assertAlmostEqual(radius.capacity(n), 2 * np.sin(np.pi / n) / side, delta=5e-14)
            factors = radius.factors(n)
            self.assertLess(factors["area"], factors["capacity"])
            self.assertLess(factors["capacity"], factors["perimeter"])
            self.assertLess(factors["uniform"], factors["capacity"])
            self.assertAlmostEqual(factors["uniform"], radius.uniform_gmd(n, 48), delta=1e-14)

    @unittest.skipUnless(find_spec("scipy"), "cross-section control needs SciPy")
    def test_two_directions(self):
        from . import radius

        self.assertEqual(len(rows("radius")), 24)
        for exchange, n in ((0, 8), (0, 12), (0, 16), (1, 12)):
            original = get(
                "rwg_line",
                level=2,
                order=12,
                sides=n,
                diagonal="plain",
                exchange_m=exchange,
                m="full",
            )
            key = dict(sides=n, exchange_m=exchange)
            initial = get("radius", **key, method="vertex")
            offset = float(initial["dx_ohm"])
            self.assertLess(offset, -3.0)
            for r in rows("radius", **key):
                z = complex(float(r["polygon_r_ohm"]), float(r["polygon_x_ohm"]))
                circle = complex(float(r["circle_r_ohm"]), float(r["circle_x_ohm"]))
                if r["method"] == "enlarged":
                    self.assertAlmostEqual(float(r["vertex_mm"]) * radius.capacity(n), 1.0)
                    self.assertEqual(r["circle_mm"], "1")
                    self.assertEqual(r["circle_x_ohm"], initial["circle_x_ohm"])
                else:
                    self.assertEqual(z, impedance(original))
                    self.assertEqual(r["vertex_mm"], "1")
                    self.assertAlmostEqual(float(r["circle_mm"]), radius.factors(n)[r["method"]])
                delta = complex(float(r["dr_ohm"]), float(r["dx_ohm"]))
                self.assertAlmostEqual(z - circle, delta, delta=1e-8)
                fraction = float(r["residual_x_fraction"])
                self.assertAlmostEqual(fraction, abs(delta.imag / offset), delta=1e-10)
                if r["method"] in ("capacity", "enlarged"):
                    self.assertLess(fraction, 0.25)
            self.assertAlmostEqual(
                float(get("radius", **key, method="capacity")["dx_ohm"]),
                float(get("radius", **key, method="enlarged")["dx_ohm"]),
                delta=0.0003,
            )

    @unittest.skipUnless(find_spec("scipy"), "fixed faces need SciPy")
    def test_static_and_unchanged_faces(self):
        from . import faceted_line, radius, strips

        for n in (4, 8, 12):
            r = []
            for k in (1, 2, 3, 4, 8):
                factor, weights = strips.static(n, k)
                self.assertAlmostEqual(weights.sum(), 1.0)
                self.assertTrue((weights > 0).all())
                np.testing.assert_allclose(weights, weights[::-1], atol=1e-13, rtol=0)
                self.assertLess(factor, radius.capacity(n))
                r.append(factor)
            self.assertAlmostEqual(r[0], radius.uniform_gmd(n), delta=1e-14)
            self.assertAlmostEqual(r[0], r[1], delta=1e-14)
            self.assertTrue((np.diff(r[1:]) > 0).all())
        for level in (1, 2):
            for k in (1, 2, 3, 4):
                t = faceted_line.mesh(level, 8, strips=k)
                p = t.points[t.triangles]
                # Each face must cover the same patch with the same normal.
                v = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
                group = v.reshape(-1, 2 * k, 3)
                total = group.sum(axis=1)
                if k == 1:
                    reference = total
                np.testing.assert_allclose(total, reference, atol=1e-14, rtol=0)
                length = np.linalg.norm(group, axis=-1).sum(axis=1)
                np.testing.assert_allclose(
                    length, np.linalg.norm(total, axis=-1), atol=1e-14, rtol=0
                )


class IndependentEdges(unittest.TestCase):
    def test_triangulated_line(self):
        def common(r):
            return complex(float(r["cm8_real_a"]), float(r["cm8_imag_a"]))

        full = rows("rwg_line", m="full")
        self.assertEqual(len(full), 12)
        for r in full:
            self.assertLess(float(r["residual"]), 1e-9)
            self.assertLess(abs(float(r["defect_pp"])), 1e-7)
            key = {k: r[k] for k in ("level", "sides", "diagonal", "order", "exchange_m")}
            c0, c1, c2, _ = map(impedance, rows("rwg_line", **key))
            z = impedance(r)
            delta = complex(float(r["dr_ohm"]), float(r["dx_ohm"]))
            self.assertAlmostEqual(z - c0, delta, delta=1e-8)
            self.assertLess(abs(z - c1), 1e-4)
            self.assertLess(abs(z - c2), 1e-6)
            if r["exchange_m"] == "0":
                self.assertLess(abs(common(r)), 1e-12)
            else:
                ref = get("common", level=r["level"], exchange_m=1, m=2)
                self.assertLess(abs(common(r) / common(ref) - 1), 0.012)

        def line(sides, order=12):
            return get("rwg_line", level=2, sides=sides, exchange_m=0, order=order, m="full")

        def correction(r):
            return complex(float(r["dr_ohm"]), float(r["dx_ohm"]))

        ref0, _, ref2, *_ = map(
            impedance,
            rows("surface", study="base", case="doublet", radius_mm=10, level=2, degree=2),
        )
        gaps = [abs(correction(line(n)) / (ref2 - ref0) - 1) for n in (8, 12, 16)]
        self.assertTrue((np.diff(gaps) < 0).all())
        self.assertLess(gaps[-1], 0.025)
        # The same meshes do not yet resolve the absolute port to that scale.
        self.assertGreater(abs(impedance(line(16)) - ref2), 3.0)
        self.assertLess(abs(correction(line(8)) - correction(line(8, 20))), 5e-6)

    @unittest.skipUnless(find_spec("scipy"), "RWG assembly needs SciPy")
    def test_line_geometry_and_signed_cut(self):
        from . import faceted_line, rwg

        for q, n, flip, exchange in ((1, 8, False, 0), (2, 12, True, 1), (3, 8, False, 0)):
            mesh = faceted_line.mesh(q, n, exchange=exchange, flip=flip)
            self.assertEqual(mesh.hz, 7100000)
            self.assertEqual(len(mesh.points), (98 * q + 1) * n)
            _, inc = rwg.edges(mesh.triangles)
            self.assertEqual(inc.shape, (6 * 98 * q * n, (3 * 98 * q - 1) * n))
            xyz = mesh.points[mesh.triangles]
            normal = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
            area = np.linalg.norm(normal, axis=1) / 2
            self.assertTrue(np.all(area > 0))
            unit = normal / (2 * area[:, None])
            np.testing.assert_allclose(unit[::2], unit[1::2], atol=1e-11, rtol=0)
            on = mesh.drive.any(axis=1)
            np.testing.assert_allclose(
                mesh.drive[on], np.tile([0.0, 25.0, 0.0], (on.sum(), 1)), atol=1e-13
            )
            self.assertAlmostEqual(
                area[on].sum(), 0.04 * 2 * n * 0.001 * np.sin(np.pi / n), delta=1e-14
            )
            # Prescribe unrelated axial currents and compute edge fluxes
            # from the triangle normals, independently of the cut routine.
            plus, minus = 1 + 0.25j, -0.4 + 0.08j
            amplitude = np.where(xyz.mean(axis=1)[:, 1] > 0, plus, minus)
            edges = np.roll(xyz, -2, axis=1) - np.roll(xyz, -1, axis=1)
            flux = (
                np.cross(edges, unit[:, None, :])[..., 2]
                * amplitude[:, None]
                / (2 * n * 0.001 * np.sin(np.pi / n))
            )
            sol = rwg.Currents(0, 0, 0, 0, flux)
            cm, dm = faceted_line.midpoint(mesh, sol, n)
            self.assertAlmostEqual(cm, (plus + minus) / 2, delta=1e-12)
            self.assertAlmostEqual(dm, (plus - minus) / 2, delta=1e-12)

    def test_physical_sheet_and_junction(self):
        for name in ("straight", "bend", "fan"):
            table = "rwg_" + name
            for r in rows(table):
                self.assertLess(float(r["residual"]), 1e-9)
                self.assertLess(abs(float(r["defect_pp"])), 1e-7)
                if name == "fan":
                    self.assertLess(float(r["closure_a"]), 1e-12)

            def value(order, layout):
                return impedance(get(table, level=2, sides=8, diagonal=layout, order=order))

            self.assertLess(abs(value(12, "plain") - value(12, "flip")), 1e-7)
            self.assertLess(abs(value(12, "plain") - value(20, "plain")), 1e-4)
        for r in rows("sectors", case="straight"):
            base = get(
                "rwg_straight", level=r["level"], sides=r["sides"], order=12, diagonal="plain"
            )
            self.assertLess(abs(impedance(r) - impedance(base)), 1e-7)
        changes = []
        for n in (8, 12, 16, 20):
            base = get("rwg_bend", level=4, sides=n, order=12, diagonal="plain")
            z = impedance(base)
            c0, c1, c2 = map(impedance, rows("sectors", case="bend", level=4, sides=n))
            self.assertLess(abs(c2 - z), 0.00001)
            self.assertLess(abs(c1 - z), 0.0004)
            changes.append((z - c0).imag)
        self.assertTrue((np.diff(changes) < 0).all())
        self.assertAlmostEqual(changes[-1], -0.13249, delta=0.002)

    @unittest.skipUnless(find_spec("scipy"), "RWG assembly needs SciPy")
    def test_live_sector_restriction(self):
        from . import facets, rwg, sectors

        mesh = facets.straight()
        system = rwg.equation(mesh, order=8, threads=1)
        uniform = sectors.constrained(mesh, 8, 0, system)
        richer = sectors.constrained(mesh, 8, 2, system)
        self.assertLess(abs(uniform.z - richer.z), 1e-7)
        self.assertEqual(5 * uniform.unknowns, richer.unknowns)
