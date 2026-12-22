"""Tests of the post hoc straight-dipole end-condition controls."""

import csv
from pathlib import Path
import unittest

import numpy as np
import torch

from experiments.galerkin import meshes, rims, sinusoidal
from antsolve.kernels import Plan


def impedance(row):
    return complex(float(row["r_ohm"]), float(row["x_ohm"]))


def evidence():
    path = Path(rims.__file__).with_name("evidence") / "rims.csv"
    with path.open(encoding="utf-8") as stream:
        return {
            (
                int(r["hz"]),
                int(r["count"]),
                int(r["parts"]),
                r["move"],
                r["method"],
                int(r["order"]),
            ): r
            for r in csv.DictReader(stream)
        }


class RimTests(unittest.TestCase):
    def test_only_terminal_pieces_change_and_interior_join_is_untouched(self):
        for sample in (meshes.dipole(24, move="tip"), meshes.dipole(37, hz=550000000)):
            plan = Plan(sample.model)
            g = plan.geometry()
            old = sinusoidal._trial(plan, g)
            zero = rims.zero_tips(g, old)
            torch.testing.assert_close(old[1:-1], zero[1:-1], atol=0, rtol=0)
            for i, sign in ((0, -1), (-1, 1)):
                h = sign * rims.K * g.length[i] / 2
                a, b, c = zero[i] - old[i]
                join = a - b * h.sin() - 2 * c * (h / 2).sin().square()
                slope = b * h.cos() + c * h.sin()
                self.assertLess(join.abs().max(), 1e-14)
                self.assertLess(slope.abs().max(), 1e-13)
            self.assertGreater(rims.audit(g, old)["trial_tip"], 0.1)
            self.assertLess(rims.audit(g, zero)["trial_tip"], 1e-14)

    def test_exact_overlap_against_direct_integration(self):
        # The weak operator contains a minus sign between the two products.
        x, w = np.polynomial.legendre.leggauss(16)
        length = np.array([0.03, 0.01, 0.00005])
        p = np.array([0.015, -0.007, 0.00001])
        q = np.array([-0.013, -0.005, -0.00002])

        def basis(center):
            t = rims.K * (center[:, None] + length[:, None] * x / 2)
            f = np.stack([np.ones_like(t), np.sin(t), -2 * np.sin(t / 2) ** 2], -1)
            df = np.stack([np.zeros_like(t), np.cos(t), -np.sin(t)], -1)
            return f, df

        a, da = basis(p)
        b, db = basis(q)
        value = np.einsum("nki,nkj,k->nij", a, b, w / 2)
        value -= np.einsum("nki,nkj,k->nij", da, db, w / 2)
        exact = rims.overlap(*map(torch.as_tensor, (p, q, length)))
        np.testing.assert_allclose(exact.numpy(), value.reshape(-1, 9), rtol=1e-13, atol=1e-15)

    def test_shortest_graded_tip_and_reduced_strong_weak_agreement(self):
        sample = next(
            s
            for s in rims.samples()
            if s.move == "tips" and s.count == 64 and s.frequency_hz == 550000000
        )
        plan = Plan(sample.model)
        g = plan.geometry()
        zero = rims.zero_tips(g, sinusoidal._trial(plan, g))
        clean = rims.conforming(g, zero)
        torch.testing.assert_close(clean[:, 0], zero[:, 0], atol=0, rtol=0)
        check = rims.audit(g, clean)
        self.assertEqual(check["center_rank"], plan.n)
        self.assertLess(check["center_condition"], 2.06)
        self.assertLess(check["trial_tip"], 1e-14)
        self.assertLess(check["join_jump"], 1e-12)
        self.assertLess(check["slope_jump"], 1e-10)
        strong, b = sinusoidal._system(plan, g, clean, "galerkin", 16, 8)
        weak, rhs = rims.weak(plan, g, clean, "reduced", 16)
        torch.testing.assert_close(b, rhs)
        self.assertLess((strong - weak).norm() / strong.norm(), 1e-10)
        matrix, rhs = rims.weak(plan, g, clean, "tube", 16)
        z = 1 / torch.vdot(rhs, torch.linalg.solve(matrix, rhs)).item()
        saved = evidence()[550000000, 64, 6, "tips", "zero_tube", 16]
        self.assertLess(abs(z - impedance(saved)), 1e-6)

    def test_saved_bias_and_integration_checks(self):
        rows = evidence()
        ref = rims._references()
        for sample in rims.samples():
            _, hz, n, parts, move = sample.key
            key = (hz, n, parts, move)
            zero = rows[key + ("zero", 16)]
            clean = rows[key + ("conforming", 16)]
            weak = rows[key + ("zero_weak", 16)]
            tube = rows[key + ("zero_tube", 16)]
            self.assertEqual(int(zero["center_rank"]), 2 * n + parts)
            self.assertEqual(zero["unknowns"], tube["unknowns"])
            self.assertLess(abs(impedance(zero) - impedance(clean)), 1e-6)
            self.assertLess(abs(impedance(weak) - impedance(clean)), 1e-4)
            self.assertLess(float(weak["weak_matrix_rel"]), 1e-10)
            delta = impedance(tube) - impedance(ref[hz])
            self.assertAlmostEqual(abs(delta), float(tube["dz_ohm"]), places=8)
            ratio = float(tube["radiated_w"]) / float(tube["accepted_w"])
            self.assertAlmostEqual(ratio, 1, places=9)
            if move == "tips":
                linear = rows[key + ("tube", 16)]
                for field in ("dz_ohm", "d90_v", "d45_v"):
                    self.assertLess(float(tube[field]), float(linear[field]))
            if hz in (meshes.F0, 550000000) and move == "tips":
                fine = rows[key + ("zero_tube", 24)]
                self.assertLess(abs(impedance(tube) - impedance(fine)), 1e-6)
