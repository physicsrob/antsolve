"""Check evidence for independent refinement and the reserved prediction."""

from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

from .tables import read, impedance

DATA = Path(__file__).parent / "evidence"


def rows(table, **key):
    return [r for r in read(DATA, table) if all(r[k] == str(v) for k, v in key.items())]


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


class IndependentEdges(unittest.TestCase):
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
