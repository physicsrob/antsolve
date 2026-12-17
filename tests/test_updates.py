import csv
import unittest

import numpy as np
from scipy.linalg import lu_factor

from experiments.incremental.reflector import invariant
from experiments.incremental.schur import Environment
from experiments.incremental.updates import rank_one
from experiments.reference.models import RESULTS, Model, Wire, reflector
from experiments.tensor.integrals import independent
from experiments.tensor.quadrature import moment


class Reuse(unittest.TestCase):
    def test_schur(self):
        rng = np.random.default_rng(41)
        z = rng.normal(size=(13, 13)) + 1j * rng.normal(size=(13, 13)) + 2 * np.eye(13)
        m = 9
        cache = Environment.factor(z[:m, :m])
        rhs = rng.normal(size=(13, 3)) + 1j * rng.normal(size=(13, 3))
        for b in [rhs, rhs[:, 0], np.arange(13) > 9]:
            b = b.astype(complex)
            x = cache.solve(z[:m, m:], z[m:, :m], z[m:, m:], b)
            np.testing.assert_allclose(z @ x, b, rtol=1e-11, atol=1e-11)

    def test_cache_key(self):
        self.assertEqual(invariant(reflector()), invariant(reflector(spacing=0.3)))
        self.assertNotEqual(invariant(reflector()), invariant(reflector(ground=2)))
        with self.assertRaises(ValueError):
            invariant(reflector(spacing=0))
        with self.assertRaises(ValueError):
            invariant(reflector(spacing=0.0019))

    def test_disjoint_radii_inside_join_tolerance(self):
        arm = Wire(1, 10, (0, 0, -0.25), (0, 0, 0), 1e-6)
        for n, gap in [(10, 20e-6), (5, 35e-6), (20, 20e-6)]:
            moving = Wire(2, n, (0, gap, 0), (0, gap, 0.25), 1e-6)
            with self.assertRaises(ValueError):
                invariant(Model((arm, moving), ((2, 1, 1),)))
        clear = Wire(2, 10, (0, 30e-6, 0), (0, 30e-6, 0.25), 1e-6)
        invariant(Model((arm, clear), ((2, 1, 1),)))

    def test_whole_sweep(self):
        with (RESULTS / "whole_sweep.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 27)
        for env, pattern in [("77", "True"), ("1025", "False"), ("1025", "True")]:
            selected = [r for r in rows if r["env"] == env and r["pattern"] == pattern]
            for method in ("reference", "lapack", "retained"):
                order = [int(r["order"]) for r in selected if r["method"] == method]
                self.assertEqual(sorted(order), [0, 1, 2])
            for trial in ("0", "1", "2"):
                group = [r for r in selected if r["trial"] == trial]
                self.assertEqual(len(group), 3)
                self.assertEqual(len({r["spacings_m"] for r in group}), 1)
                self.assertEqual({r["method"] for r in group}, {"reference", "lapack", "retained"})
                for row in group:
                    self.assertEqual(len(set(row["spacings_m"].split())), 5)
                    keys = ["currents_rel", "power_rel", "impedance_rel"]
                    if row["pattern"] == "True":
                        keys.extend(["etheta_rel", "ephi_rel", "gain_error_db"])
                    for key in keys:
                        self.assertLess(float(row[key]), 1e-6)

    def test_rank_one(self):
        z = np.array([[2j, 1], [1.3, 4]], complex)
        b = np.array([1.0, 2j])
        v = np.array([1j, 2])
        loads = np.array([0.0, 0.5 + 1j])
        x = rank_one(lu_factor(z), b, 1, v, loads)
        for i, load in enumerate(loads):
            updated = z.copy()
            updated[1] += load * v
            np.testing.assert_allclose(updated @ x[:, i], b, atol=1e-12)
        with self.assertRaises(ArithmeticError):
            rank_one(lu_factor(np.eye(2, dtype=complex)), b, 1, np.array([0, 1]), np.array([-1.0]))

    def test_integral(self):
        for z, r, h in [
            (0, 1e-5, 0.05),
            (0.05, 0.001, 0.05),
            (0.06, 0.04, 0.03),
            (0.1, 0.01, 0.005),
        ]:
            ref = independent(z, r, h)
            self.assertLess(abs(moment(np, z, r, h, 6) / ref - 1), 1e-9)
