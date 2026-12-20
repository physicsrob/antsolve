"""Small live checks and separate consistency checks on the published comparison."""

import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.polynomial.legendre import legder, legvander
from scipy.special import roots_legendre

from .gauss import contour, axis
from .model import ETA, K, WIRE, Problem, arms
from .study import CASES, sample
from ..ilic.wire import point_matrix
from .surface import mesh


def direct_wire():
    """Independent E, eta H tested on quadratic bubbles of the opposite face."""
    t, w = roots_legendre(16)
    xi = np.r_[-np.ones(len(t)), np.ones(len(t))]
    s = np.tile(t, 2)
    z = xi * (1 + s) / 4
    a = legvander(s, 6) @ arms()
    b = 4 * xi[:, None] * (legvander(s, 5) @ legder(arms()))
    phi = np.arange(8) * np.pi / 4
    pos = np.column_stack(
        (
            np.tile(WIRE.radius_m * np.cos(phi), len(z)),
            np.tile(WIRE.radius_m * np.sin(phi), len(z)),
            np.repeat(z, 8),
        )
    )
    shunt = np.repeat(np.tile(w, 2) / 32, 8)
    weight = shunt[:, None] * np.repeat(a, 8, axis=0)
    div = shunt[:, None] * np.repeat(b, 8, axis=0)
    t, w = roots_legendre(10)
    y, z = (v.ravel() for v in np.meshgrid(t, t))
    xyz = np.column_stack((np.full_like(y, 1.01), (1 + y) / 4, (1 + z) / 4))
    d = xyz[:, None] - pos
    r = np.linalg.norm(d, axis=-1)
    g = np.exp(-1j * K * r) / (4 * np.pi * r)
    grad = d * (-(1j * K + 1 / r) * g / r)[:, :, None]
    out = []
    for axis_, x in [(1, y), (2, z)]:
        bubble = 3 * (x * x - 1) * np.outer(w, w).ravel() / 16
        e = -1j * ETA / K * (grad[:, :, axis_] @ div)
        if axis_ == 2:
            e -= 1j * K * ETA * (g @ weight)
        h = -ETA * (grad[:, :, 0] @ weight) if axis_ == 1 else np.zeros_like(e)
        out.append([bubble @ e, bubble @ h])
    return np.asarray(out)


class Live(unittest.TestCase):
    def test_kernel_and_gradients(self):
        r = np.geomspace(0.003, np.sqrt(3), 50)
        for k in (K, K * np.sqrt(2)):
            t, w = contour(k, 0.002, 15)
            g = np.exp(-1j * k * r) / (4 * np.pi * r)
            parts = np.exp(-(np.outer(r, t) ** 2))
            np.testing.assert_allclose(parts @ w, g, rtol=5e-10)
            np.testing.assert_allclose(
                -2 * r * (parts @ (w * t * t)), (-1j * k - 1 / r) * g, rtol=1e-9
            )
            knots = np.array([0, 0.01, 0.2, 0.5])
            for sign in (-1, +1):
                v, d = axis(t, knots, 3, sign, 32)
                np.testing.assert_allclose(v, v.swapaxes(-1, -2), atol=2e-14)
                np.testing.assert_allclose(d, -sign * d.swapaxes(-1, -2), atol=5e-13)

    def test_independent_wire_projection(self):
        a = Problem(mesh(2, 1, 1), 2, order=14, interval_rule=40)
        ref = direct_wire()
        for m, basis in enumerate((a.j, a.m)):
            rhs = a.rhs[a.j.n :] if m else a.rhs[: a.j.n]
            for k, g in enumerate(basis.pieces[3:5]):
                # Find the order-two longitudinal bubble and constant transverse mode.
                idx = 4 if k == 0 else 2
                (col,) = g.matrix[idx, :].indices
                np.testing.assert_allclose(rhs[col], ref[k, m], rtol=2e-8, atol=1.0e-9)

    def test_uniform_port(self):
        w = point_matrix(WIRE, 6, 32768)
        air, loaded = sample("uniform", w)
        self.assertEqual(loaded["n"], 384)
        self.assertAlmostEqual(loaded["dg_us"], 7.12632, places=4)
        self.assertLess(loaded["power_relative"], 1e-6)
        self.assertLess(air["dg_us"], -20)


class Evidence(unittest.TestCase):
    def test_controlled_comparisons(self):
        here = Path(__file__).resolve().parent
        with (here / "results.csv").open() as f:
            data = {(r["case"], int(r["eps"])): r for r in csv.DictReader(f)}
        self.assertEqual(set(data), {(c, e) for c in CASES for e in (1, 2)})

        def value(c, e=2):
            row = data[c, e]
            return complex(float(row["dg_us"]), float(row["db_us"]))

        self.assertLess(abs(value("middle") - value("integration")), 1e-4)
        self.assertLess(abs(value("uniform") - value("uniform-check")), 1e-4)
        self.assertLess(abs((value("uniform-x") - value("uniform")).real), 1)
        self.assertGreater((value("uniform-y") - value("uniform")).real, 10)
        self.assertGreater((value("local-y") - value("uniform-y")).real, 4)
        self.assertLess(abs(value("refined", 1)), 0.1)
        with (here.parent / "ilic" / "loaded.csv").open() as f:
            ref = next(
                r
                for r in csv.DictReader(f)
                if r["n"] == "26" and r["drive"] == "p6" and r["level"] == "10"
            )
        dy = complex(float(ref["delta_g_us"]), float(ref["delta_b_us"]))
        self.assertLess(abs(dy - value("refined")), 0.5)
        self.assertLess(abs(dy - value("degree-finer")), 0.5)

    def test_strip(self):
        with Path(__file__).with_name("strip.csv").open() as f:
            rows = {r["case"]: r for r in csv.DictReader(f)}
        for case in ("uniform", "uniform-x", "uniform-z"):
            self.assertGreater(float(rows[case]["relative"]), 0.59)
        self.assertLess(float(rows["local-y4"]["relative"]), 0.015)
        self.assertLess(float(rows["refined"]["relative"]), 0.01)
