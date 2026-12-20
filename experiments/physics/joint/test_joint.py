"""Fast live checks and separate assertions about the saved experiments."""

import unittest

import numpy as np

from ..boundary import cube
from ..reflector import model
from ..volume.vie import Cube
from .air import Resolution, evaluate
from .automatic import comparison
from .coupling import Metal, Volume, solve
from .evidence import HERE, number, read
from .graded import graded
from .interpolate import CENTER, SIDE, Region
from .power import projected, radiation
from .receive import experiment, setups, verify_slopes
from .transmission import Boundary, Sampled, SampledBoundary, test_sources as direct_sources


class Joint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m = Resolution(wire=1, plate=6, order=9).assemble()
        cls.metal = Metal(cls.m)
        cls.cube = Cube(3, SIDE, cls.m.k)
        cls.region = Region(8)
        cls.fields = model.fields(cls.m, cls.region.points, order=8)

    def block(self, chi):
        return Volume(self.cube, self.region, self.fields[0], chi)

    def test_no_silent_omission(self):
        # Each object contributes a separate column in the contracted map.
        from scipy import sparse

        i = self.metal.empty
        m = self.m
        line, sheet = m.line, m.sheet
        sources = [
            (line.samples(m.k, 8), sparse.csr_matrix((line.trial @ i[: m.nwire])[:, None])),
            (sheet.samples(8), sparse.csr_matrix((sheet.inc @ i[m.nwire :])[:, None])),
        ]
        e, h = projected(m.k, sources, self.region.points[:3])
        for value, f in zip((e, h), self.fields, strict=True):
            np.testing.assert_allclose(value.ravel(), f[:9] @ i, rtol=1e-10, atol=1e-12)
        with self.assertRaises(ValueError):
            model._project(m.k, sources, self.region.points[:1], 1, True, True)

    def test_dense_autograd(self):
        for chi in (0.0, 1.0 - 0.2j):
            rows = comparison(self.metal, self.cube, self.region, self.fields[0], chi)
            for row in rows:
                self.assertLess(row["error"] / row["scale"], 2e-9, row)

    def test_material_map(self):
        row = graded(self.metal, self.region, self.fields[0], 4)
        self.assertLess(row["max_autograd_error"], 1e-9)
        self.assertLess(row["error"], 1e-7)
        self.assertGreater(row["power_W"], 0.0)

    def test_receive_both_polarizations(self):
        sizes = (("volume", 4), ("boundary", 2))
        for method, n, make in setups(self.m, self.region, self.fields, sizes):
            with self.subTest(method=method):
                rows = list(experiment(self.metal, make, n=n, method=method))
                verify_slopes(self.metal, make, rows, 1e-4)
                self.assertEqual([r["polarization"] for r in rows], ["p", "q"])
                for r in rows:
                    self.assertLess(r["exchange_error"], 1e-4)
                    self.assertLess(r["derivative_error"], 1e-4)
                    self.assertGreater(r["omit_error"], 0.05)

    def test_energy_and_convergence_guard(self):
        block = self.block(1.0 - 0.2j)
        r = solve(self.metal, block)
        self.assertLess(abs(r.z - r.metal.z0 - r.dz), 5e-8)
        self.assertLess(abs(radiation(block, r)["imbalance"]), 2e-4)
        self.assertGreater(block.watts(r), 0.0)
        with self.assertRaises(ArithmeticError):
            solve(self.metal, block, limit=1)
        with self.assertRaises(ValueError):
            self.block(1.0 + 0.2j)

    def test_surface_response(self):
        p = cube(CENTER, SIDE, 2, self.m.k, order=8)
        b = SampledBoundary(Sampled(p, self.fields, self.region), 1.0 - 0.2j)
        integrated = direct_sources(p, self.m, model.fields, order=8)
        direct = Boundary(p, integrated, b.chi)
        s, t = solve(self.metal, b), solve(self.metal, direct)
        self.assertLess(abs(s.dz / t.dz - 1), 1e-3)
        self.assertLess(abs(b.gradients(s)[0] / direct.slope(t) - 1), 1e-3)
        self.assertLess(abs(radiation(b, s)["imbalance"]), 2e-4)
        # Compare projections at the same incident vector before a port solve
        # could cancel errors in the electric and magnetic reactions.
        rhs = b.sampling.test(self.metal.empty)
        self.assertLess(
            np.linalg.norm(rhs - integrated @ self.metal.empty) / np.linalg.norm(rhs), 1e-3
        )
        sign_check = self.metal.empty @ b.sampling.feedback(s.state)
        self.assertLess(abs(sign_check + p.reaction(rhs, s.state)), 1e-14)


class Evidence(unittest.TestCase):
    def test_prespecified_comparison(self):
        table = evaluate(read(HERE / "air.csv"), read(HERE / "translation.csv"))
        self.assertEqual([r["quantity"] for r in table], ["S", "Tx", "Tz"])
        for r, stored in zip(table, read(HERE / "comparison.csv"), strict=True):
            self.assertEqual(r["result"], "pass", r)
            self.assertAlmostEqual(r["error_pct"], float(stored["error_pct"]), places=9)
            self.assertAlmostEqual(r["combined_pct"], float(stored["combined_pct"]), places=9)
            self.assertLess(max(r["bare_pct"], r["plate_pct"]), 0.5)
            self.assertGreater(r["omit_pct"], 50.0)

    def test_local_power_negative_control(self):
        rows = read(HERE / "energy.csv")
        self.assertEqual({r["method"] for r in rows}, {"boundary6", "volume8"})
        for row in rows:
            inward, loss, internal, omission = (
                float(row[f + "_W"]) for f in ("inward", "loss", "interior", "omitted_sheet")
            )
            if row["lossless"] == "True":
                self.assertLess(abs(inward), 1e-9)
                self.assertGreater(abs(omission), 1e-6)
            else:
                self.assertLess(abs(inward / loss - 1), 5e-5)
                self.assertLess(abs(inward / internal - 1), 3e-4)
                self.assertGreater(abs(omission / loss - 1), 0.15)

    def test_loaded_consistency(self):
        def rows(name, n):
            return {
                (r["metal"], r["contrast"]): r
                for r in read(HERE / name)
                if r["case"] == "anchor" and int(r["n"]) == n and r["contrast"] in ("clear", "loss")
            }

        a, b = rows("volume.csv", 32), rows("boundary.csv", 8)
        self.assertEqual(len(a), 4)
        self.assertEqual(a.keys(), b.keys())
        for k, row in a.items():
            self.assertLess(abs(number(row, "dZ") / number(b[k], "dZ") - 1), 0.002)
            for key in ("dchi", "dx", "dy", "dz"):
                self.assertLess(abs(number(row, key) / number(b[k], key) - 1), 0.005)
        for r in read(HERE / "finite-difference.csv"):
            self.assertLess(float(r["relative"]), 0.001)


if __name__ == "__main__":
    unittest.main()
