"""Cross a sheet with a known current and integrate E × H* on a closed cylinder."""

from dataclasses import replace
from math import pi
from types import SimpleNamespace
import unittest

import numpy as np

from . import geometry, local


def _prescribed():
    z = np.array([-0.007, -0.003, 0.0, 0.003, 0.007])
    current = 1e-3 * np.array([0.0, 1 + 0.4j, 0.65 + 0.15j, -0.1 + 0.7j, 0.0])
    p = geometry._Path((0, 0, z[0]), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    for h in np.diff(z):
        p.line(h, 1)
    return p.tube(geometry.F0), z, current


def _direct(n, ns, nphi, bubble=None):
    """Direct curl H, potential E and weak work with independent source quadrature."""
    tube, z, current = _prescribed()
    a, k, eta = tube.a, tube.k, 376.73
    q = np.diff(current) / np.diff(z)
    if bubble is None:
        bubble = np.zeros(tube.n)

    def evaluate(panel, pos):
        length = tube.length[panel]
        u = (pos - z[panel]) / length
        b = bubble[panel]
        value = current[panel] + q[panel] * (pos - z[panel]) + 4 * b * u * (1 - u)
        derivative = q[panel] + 4 * b * (1 - 2 * u) / length
        return value, derivative

    # Axial currents are rotationally symmetric. Resolve the observer azimuth
    # and the jump at the cut on each side of the sheet.
    v, wv = local._rule(ns)
    t, wt = local._rule(nphi)
    dphi = 2 * np.sin(pi * t**6 / 2) ** 2
    wt = wt * 6 * t**5

    def project(rho, zz, target=None):
        rho, zz = np.broadcast_arrays(rho, zz)
        rho, zz = rho[:, None], zz[:, None]
        dx = rho - a + a * dphi
        d = np.sqrt((rho - a) ** 2 + 2 * rho * a * dphi)
        out = np.zeros((3, len(zz)), dtype=complex)
        if target is not None:
            ip, qp = evaluate(target, zz)
        for j in range(tube.n):
            # s = z_obs + d sinh(u) resolves narrow peaks. ds = R du.
            lo = np.arcsinh((z[j] - zz) / d)
            hi = np.arcsinh((z[j + 1] - zz) / d)
            parts = np.ceil((hi - lo) / 1.5).astype(int)
            width = (hi - lo) / parts
            for band in range(parts.max()):
                row, col = np.nonzero(parts > band)
                du = width[row, col, None]
                u = lo[row, col, None] + (band + v) * du
                r = d[row, col, None] * np.cosh(u)
                dz = -d[row, col, None] * np.sinh(u)
                i, di = evaluate(j, zz[row] - dz)
                g = du * wv * wt[col, None] * np.exp(-1j * k * r) / (4 * pi)
                if target is not None:
                    value = (g * (k * k * ip[row].conj() * i - qp[row].conj() * di)).sum(1)
                    np.add.at(out[0], row, 1j * eta / k * value)
                else:
                    b = g * (1 + 1j * k * r) / r**2
                    np.add.at(out[0], row, 1j * eta / k * (di * b * dx[row, col, None]).sum(1))
                    np.add.at(out[1], row, -1j * eta / k * (k * k * i * g - di * dz * b).sum(1))
                    np.add.at(out[2], row, (i * dx[row, col, None] * b).sum(1))
        return out

    x, w = local._rule(n)
    radius, bottom = 0.004, -0.010
    # Outward 1/2 Re(E × H*) on side, lower disk and both parts of upper disk.
    _, ez, h = project(radius, bottom * (1 - x))
    direct = pi * radius * bottom * np.dot(w, (ez * h.conj()).real)
    r = x * radius
    er, _, h = project(r, bottom)
    direct -= pi * radius * np.dot(w * r, (er * h.conj()).real)
    for step in (-a, radius - a):
        r = a + step * x**4
        er, _, h = project(r, 0.0)
        direct += pi * abs(step) * np.dot(w * r * 4 * x**3, (er * h.conj()).real)

    weak = 0.0
    for j in range(2):
        length = z[j + 1] - z[j]
        s = np.r_[z[j] + length * x**4 / 2, z[j + 1] - length * x**4 / 2]
        weight = np.tile(2 * length * w * x**3, 2)
        value = project(a, s, target=j)[0]
        weak += 0.5 * np.dot(weight, value.real)
    return direct, weak


def _sample(tube, m=2):
    rng = np.random.default_rng(2411)

    def values(n):
        return rng.normal(size=(n, 2 * m + 1)) + 1j * rng.normal(size=(n, 2 * m + 1))

    coeff = 0.001 * values(tube.n + 1)
    coeff[-1] = 0
    axial = coeff[tube.joint]
    return SimpleNamespace(tube=tube, axial=axial, hoop=values(tube.n), weak=np.zeros(tube.n))


def _rotate(sol, angle):
    """Change the angular origin and leave the surface and J fixed."""
    c, s = np.cos(angle), np.sin(angle)
    t = sol.tube
    tube = replace(
        t,
        e1=c * t.e1 + s * t.e2,
        e2=c * t.e2 - s * t.e1,
        curvature=t.curvature @ np.array([[c, -s], [s, c]]),
    )

    def shift(v):
        phi = angle * np.arange(1, v.shape[-1] // 2 + 1)
        out = v.copy()
        out[..., 1::2] = np.cos(phi) * v[..., 1::2] + np.sin(phi) * v[..., 2::2]
        out[..., 2::2] = np.cos(phi) * v[..., 2::2] - np.sin(phi) * v[..., 1::2]
        return out

    return SimpleNamespace(tube=tube, axial=shift(sol.axial), hoop=shift(sol.hoop), weak=sol.weak)


class TestLocal(unittest.TestCase):
    def test_direct_cylinder(self):
        tube, z, current = _prescribed()
        q = np.diff(current) / np.diff(z)
        seam = local._seam(
            tube, tube.frame(np.arange(tube.n), 0.0), 2, np.array([current[2]]), q[:, None], 12
        )
        direct, weak = _direct(24, 16, 80)
        self.assertAlmostEqual(direct, -0.000426722663, delta=1e-12)
        self.assertAlmostEqual(weak, -0.000072852942, delta=1e-12)
        self.assertAlmostEqual(direct, weak + seam, delta=1e-12)

    def test_static(self):
        # Average the asinh primitive directly. Include long wires and
        # intervals far shorter than the tube radius.
        a = 0.001
        x, w = local._rule(128)
        angle = pi * x**8
        length = a * np.array([0.0001, 1.0, 15000.0])
        primitive = np.arcsinh(length[:, None] / (2 * a * np.sin(angle / 2)))
        moments = primitive @ ((8 * w * x**7)[:, None] * np.cos(angle[:, None] * np.arange(5)))
        got, linear = local._coaxial(np.zeros(3), length, a, 0.0, 4, 12)
        np.testing.assert_allclose(got, moments, atol=5e-13, rtol=0)
        b = 2 * a * np.sin(angle / 2)
        ratio = length[:, None] / (b + np.hypot(length[:, None], b))
        exact = (primitive - 2 * ratio) @ (8 * w * x**7)
        np.testing.assert_allclose(linear, exact, atol=5e-13, rtol=0)

    def test_direct_with_quadratic_current(self):
        tube, z, current = _prescribed()
        bubble = 1e-3 * np.array([0.02 - 0.1j, 0.4 + 0.01j, -0.3 + 0.12j, 0.2 + 0.09j])
        q = np.diff(current) / np.diff(z)
        seam = local._seam(
            tube,
            tube.frame(np.arange(tube.n), 0.0),
            2,
            np.array([current[2]]),
            q[:, None],
            12,
            4 * bubble / tube.length,
        )
        direct, weak = _direct(24, 16, 80, bubble)
        self.assertAlmostEqual(direct, weak + seam, delta=1e-12)

    def test_quadratic_drive_and_remote_source(self):
        sol = _sample(geometry.bend(), m=0)
        sol.bubble = np.full(sol.tube.n, 0.0006 + 0.0008j)
        first = local.regions(sol, "bend")
        second = local.regions(sol, "bend", order=16)
        baseline = _sample(sol.tube, m=0)
        linear = local.regions(baseline, "bend")
        for f, g, b in zip(first, second, linear, strict=True):
            self.assertAlmostEqual(
                f.input - b.input, 0.0002 if f.half > 0.022 else 0.0, delta=1e-14
            )
            self.assertAlmostEqual(f.seam, g.seam, delta=1e-12)
        # Keep only a remote curved source bubble and compare to the
        # integral with its derivative projected onto constant subpanels.
        r = geometry.bend(arcs=1)
        p = np.flatnonzero(np.any(r.curvature != 0, axis=1))
        j = np.argmin(np.abs(r.origin[:, 2] + 0.022))
        x, _, e, f = r.frame(j, 0.0)
        b = local._remote(
            r, p, x, e, f, np.array([1.0 + 0j]), np.zeros((r.n, 1), complex), 12, np.ones(r.n)
        )

        def uniform(n):
            t = geometry.bend(arcs=n)
            rows = np.flatnonzero(np.any(t.curvature != 0, axis=1))
            q = np.zeros((t.n, 1))
            q[rows, 0] = 1 - 2 * (np.arange(n) + 0.5) / n
            return local._remote(t, rows, x, e, f, np.array([1.0 + 0j]), q, 8)

        self.assertGreater(abs(b), 1e-3)
        self.assertLess(abs((4 * uniform(64) - uniform(32)) / 3 - b), 1e-7)

    def test_angular_derivative(self):
        sol = _sample(geometry.bend())
        x = 0.38
        q = local._divergence(sol)
        b = np.array([1.0, np.cos(x), np.sin(x), np.cos(2 * x), np.sin(2 * x)])
        db = np.array([0.0, -np.sin(x), np.cos(x), -2 * np.sin(2 * x), 2 * np.cos(2 * x)])
        derivative = (sol.axial[:, 1] @ b - sol.axial[:, 0] @ b) / sol.tube.length + sol.hoop @ db
        np.testing.assert_allclose(q @ b, derivative, atol=1e-13)

    def test_coaxial_harmonic_against_independent_angle_pair(self):
        # Keep the active source three radii from the target, where both
        # the reduced and direct quadratures apply.
        tube, _, _ = _prescribed()
        frames = tube.frame(np.arange(tube.n), 0.0)
        q = np.zeros((tube.n, 5), dtype=complex)
        q[0, 3:] = [0.35 + 1.7j, -0.3j]
        i = np.array([0.0, 0.0, 0.0, 0.7, 0.2j])
        x, _, u, v = frames
        full = local._remote(tube, np.array([0]), x[2], u[2], v[2], i, q, 16)
        direct = 0.5 * np.real(1j * 376.73 * full / (4 * pi * tube.k))
        self.assertGreater(abs(direct), 1e-5)
        self.assertAlmostEqual(local._seam(tube, frames, 2, i, q, 12), direct, delta=1e-12)

    def test_rotating_curved_tube_frame(self):
        sol = _sample(geometry.bend(radius=0.020), m=3)
        first = local.regions(sol, "bend", order=10)
        second = local.regions(_rotate(sol, 0.48), "bend", order=14)
        self.assertEqual(first[0].input, 0.0)
        self.assertNotEqual(first[1].input, 0.0)
        self.assertEqual(first[1].input, first[2].input)
        for f, g in zip(first, second, strict=True):
            self.assertGreater(abs(f.seam), 1e-7)
            self.assertAlmostEqual(f.seam, g.seam, delta=1e-12)

    def test_distinct_doublet_boxes(self):
        sol = _sample(geometry.doublet(), m=1)
        low = local.regions(sol, order=8)
        high = local.regions(sol, order=12)
        self.assertEqual(len(low), 6)
        for f, g in zip(low, high, strict=True):
            self.assertAlmostEqual(f.error, g.error, delta=1e-11)
            self.assertEqual(f.input == 0.0, f.region == "upper")

    def test_reject_cut_inside_panel(self):
        sol = _sample(geometry.bend())
        sol.tube.origin[:, 0] += 0.0001
        with self.assertRaisesRegex(ValueError, "panel boundaries"):
            local.regions(sol, "bend")
