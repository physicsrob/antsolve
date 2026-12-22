"""Geometry and terminal tests before spending a full field solution."""

from unittest import TestCase

import numpy as np

from necneo.solvers.joint import metal
from necneo.solvers.joint.types import Port

from ..square import model, sector
from .controls import _weights, controls
from .launch import A, B, Fixture, build, current, drives
from .profile import impedance
from .york import geometry


class Launch(TestCase):
    def test_potential_and_circular_limit(self):
        c = impedance(16, B / A)
        self.assertTrue(49.92 < c < 49.93)
        self.assertLess(abs(impedance(16, B / A, 128) - c), 0.001)
        self.assertAlmostEqual(impedance(64, B / A), 50.0, delta=0.002)

    def test_drives_and_pin_cuts(self):
        for p, case, cfg in controls():
            with self.subTest(position=p, case=case):
                body = build(cfg)
                heights = body.points[:, 2] - cfg.roof
                self.assertAlmostEqual(heights.max(), cfg.length)
                copies = 2 if p == "corner" else 8
                for idx, port in enumerate(drives(cfg, body)):
                    z = body.xyz[port.drive[:, 2] > 0, :, 2]
                    self.assertAlmostEqual(np.ptp(z) * port.drive[:, 2].max(), 1.0)
                    self.assertAlmostEqual(cfg.roof - z.max(), (0.0128, 0.0144)[idx])
                reduce = sector.diagonal if copies == 2 else sector.eighth
                part = reduce(port)
                s = part.surface
                # Independently assign a unit current using the upper
                # triangles. The readout uses the adjacent lower triangles.
                z = s.xyz[:, :, 2] - cfg.roof
                pin = (
                    np.linalg.norm(s.xyz[:, :, :2] - cfg.center, axis=-1).max(axis=1)
                    < cfg.pin * 1.0001
                )
                j = np.zeros(s.n)
                depths = np.arange(3, 14) * A
                for d in depths:
                    top = (
                        pin & ((abs(z + d) < 1e-12).sum(axis=1) == 2) & (z.max(axis=1) > -d + 1e-12)
                    )
                    labels = s.mapping[top][z[top] > -d + 1e-12]
                    j[abs(labels) - 1] = -np.sign(labels) / cfg.around
                np.testing.assert_allclose(current(cfg, part, j, depths, copies), 1.0, atol=1e-14)
                np.testing.assert_allclose(current(cfg, part, -j, depths, copies), -1.0, atol=1e-14)

    def test_band_and_exterior(self):
        for p in ("center", "corner"):
            cfg = Fixture(position=p, line=0, depth=0.0)
            body = build(cfg)
            xyz = body.xyz
            d = 0.015
            z = xyz[:, :, 2]
            drive = np.zeros_like(body.triangles, dtype=float)
            drive[
                (z.min(axis=1) >= cfg.roof)
                & (z.max(axis=1) <= cfg.roof + d)
                & (z.max(axis=1) > cfg.roof),
                2,
            ] = 1 / d
            np.testing.assert_allclose(
                _weights(body, cfg.roof, d), metal.drive(Port(body, drive)), atol=1e-14
            )
            line = build(Fixture(position=p))

            def tube(b):
                return b.xyz[b.xyz[:, :, 2].max(axis=1) > cfg.roof]

            np.testing.assert_array_equal(tube(line), tube(body))

    def test_matched_sheet(self):
        for h, mhz in ((0.074, 886.73), (0.295, 238.89)):
            old, w = model.geometry(h, model.grid(h, mhz, 1))
            _, p, w1 = geometry(h, mhz, "band")
            cfg, q, w2 = geometry(h, mhz, "coax")
            self.assertEqual(w1, w)
            self.assertEqual(w2, w)
            self.assertEqual(p.surface.n, old.surface.n)
            self.assertAlmostEqual(q.surface.points[:, 2].min(), -0.0635)

            # Same cuts and drive on the rod. Outside the mouth
            # the sheet triangles of both new calculations coincide.
            def exterior(port):
                xyz = port.surface.xyz
                return xyz[
                    (xyz[:, :, 2].max(axis=1) > 0.0)
                    | (
                        (xyz[:, :, 2].min(axis=1) >= 0.0)
                        & (np.linalg.norm(xyz[:, :, :2], axis=-1).min(axis=1) >= cfg.wall - 1e-12)
                    )
                ]

            np.testing.assert_array_equal(exterior(p), exterior(q))
            for r in (p, q):
                np.testing.assert_array_equal(
                    old.surface.xyz[old.drive[:, 2] > 0], r.surface.xyz[r.drive[:, 2] > 0]
                )
            q0 = next(drives(cfg, q.surface))
            act = q0.drive[:, 2] > 0
            self.assertAlmostEqual(np.ptp(q.surface.xyz[act, :, 2]) * q0.drive[:, 2].max(), 1.0)
