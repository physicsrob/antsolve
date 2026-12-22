"""Check the shared roof rim independently of the tested voltage."""

from dataclasses import replace
from math import pi, sqrt
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround
from antsolve.solvers.joint import metal, Port
from antsolve.solvers.joint.bond import bonded_rod
from antsolve.solvers.joint.types import ETA, Currents


ROD = dict(width=0.1, depth=0.1, length=0.060, radius=0.0008, span=0.0075)
CORNER = (0.0515 / sqrt(2),) * 2


class Geometry(unittest.TestCase):
    def test_roof_and_weld(self):
        for dimensions, offset, height in (
            ({}, (0, 0), 0),
            ({}, CORNER, 0.1),
            (dict(width=0.2), (-0.04, 0.015), 0.03),
        ):
            options = ROD | dimensions
            port = bonded_rod(**options, height=height, offset=offset, around=16)
            s = port.surface
            a, b, c = s.xyz.transpose(1, 0, 2)
            n = np.cross(b - a, c - a)
            roof = np.all(s.xyz[:, :, 2] == height, axis=1)
            self.assertTrue((n[roof, 2] > 0).all())
            hole = 8 * ROD["radius"] ** 2 * np.sin(np.pi / 8)
            self.assertAlmostEqual(n[roof, 2].sum() / 2, options["width"] * options["depth"] - hole)
            rod = s.xyz[:, :, 2].max(axis=1) > height
            wall = ~(roof | rod)
            for mask, center in ((rod, offset), (wall, (0, 0))):
                self.assertTrue(((n[mask, :2] * (a[mask, :2] - center)).sum(1) > 0).all())
            roof_edges = set(abs(s.mapping[roof].ravel())) - {0}
            rim = set(abs(s.mapping[rod].ravel())) & roof_edges
            self.assertEqual(len(rim), 16)
            self.assertEqual((s.mapping == 0).sum(), 16 + 4 * 4)
            self.assertTrue((port.drive[~rod] == 0).all())

    def test_symmetry_and_drive(self):
        axis = (0, 0.001, 0.002, 0.0075, 0.02, 0.04, 0.06)
        for height in (0, 0.1):
            port = bonded_rod(**ROD, height=height, axial=axis)

            def triangles(xyz):
                return {tuple(sorted(map(tuple, t))) for t in xyz}

            xyz = port.surface.xyz
            self.assertEqual(triangles(xyz), triangles(xyz[:, :, [1, 0, 2]]))
            self.assertEqual(triangles(xyz), triangles(xyz * [1, -1, 1]))
            raised = port.with_drive(0.02, 0.02)
            self.assertIs(raised.surface, port.surface)
            for p, start, span in ((port, 0.0, ROD["span"]), (raised, 0.02, 0.02)):
                active = p.drive[:, 2] != 0
                self.assertFalse((p.drive[:, :2] != 0).any())
                np.testing.assert_allclose(p.drive[active, 2], 1 / span)
                z = xyz[active, :, 2] - height
                np.testing.assert_allclose([z.min(), z.max()], [start, start + span], atol=1e-15)
            with self.assertRaisesRegex(ValueError, "cut"):
                port.with_drive(0.003, 0.005)

    def test_cap(self):
        port = bonded_rod(**ROD, cap=True, start=ROD["length"] - ROD["span"])
        s = port.surface
        self.assertEqual((s.mapping == 0).sum(), 16)
        cap = (s.xyz[:, :, 2] == ROD["length"]).all(axis=1)
        self.assertEqual(cap.sum(), 8)
        self.assertTrue((port.drive[cap] == 0).all())
        self.assertTrue((port.drive[~cap, 2] > 0).any())

    def test_screen_and_wall_feet(self):
        for screen, offset in ((0.780, CORNER), ((0.45, 0.39), (0, 0))):
            p = bonded_rod(**ROD, height=0.1, offset=offset, screen=screen, screen_cells=4)
            s = p.surface
            on_screen = (s.xyz[:, :, 2] == 0).all(axis=1)
            a, b, c = s.xyz[on_screen].transpose(1, 0, 2)
            area = np.cross(b - a, c - a)[:, 2] / 2
            self.assertTrue((area > 0).all())
            self.assertAlmostEqual(area.sum(), np.prod(np.broadcast_to(screen, (2,))) - 0.01)
            self.assertEqual((s.mapping == 0).sum(), 8 + 4 * (4 + 2 * 4))
            joins = set(abs(s.mapping[on_screen].ravel())) & set(abs(s.mapping[~on_screen].ravel()))
            self.assertEqual(len(joins - {0}), 16)

    def test_roof_current_continues_into_tube(self):
        # Reconstruct the inward roof current independently on every edge.
        # Midpoint integration is exact for these affine vector currents.
        p = bonded_rod(**ROD, height=0.1, offset=CORNER)
        s = p.surface
        rng = np.random.default_rng(820)
        j = rng.normal(size=s.n) + 1j * rng.normal(size=s.n)
        x = Currents(s, torch.zeros(3), torch.from_numpy(j))
        xyz = s.xyz
        on_rim = abs(np.linalg.norm(xyz[:, :, :2] - CORNER, axis=2) - ROD["radius"]) < 1e-14
        take = (xyz[:, :, 2] == p.height).all(axis=1) & (on_rim.sum(axis=1) == 2)
        t = xyz[take]
        a, b = t[on_rim[take]].reshape(8, 2, 3).transpose(1, 0, 2)
        middle = (a + b) / 2
        nu = np.array([*CORNER, p.height]) - middle
        nu /= np.linalg.norm(nu, axis=1)[:, None]
        labels = s.mapping[take]
        flux = np.sign(labels) * np.r_[0, j][abs(labels)]
        area2 = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1)
        inward = np.einsum("tav,tv,ta->t", middle[:, None] - t, nu, flux) / area2
        total = inward @ np.linalg.norm(a - b, axis=1)
        self.assertAlmostEqual(total, p.rim_current(x).item(), places=12)
        with self.assertRaises(ValueError):
            p.rim_current(replace(x, j=x.j[:1]))
        with self.assertRaises(ValueError):
            bonded_rod(**ROD).rim_current(x)

    def test_inputs(self):
        for bad in (
            dict(grounded=True),
            dict(height=0.1, grounded=True, cap=True),
            dict(grounded=1),
            dict(screen=0.78),
            dict(height=0.1, grounded=True, screen=0.78),
            dict(height=0.1, screen=(0.1, 0.3)),
            dict(height=0.1, screen=0.78, screen_cells=2**56),
            dict(offset=(0,)),
            dict(offset=(0.05, 0)),
            dict(offset=(False, 0)),
            dict(radius=0.04),
            dict(height=-0.1),
            dict(depth=[0.1]),
            dict(width=np.nan),
            dict(length=0),
            dict(radius=0),
            dict(cap=1),
            dict(axial=True),
            dict(axial=0),
            dict(axial=(0, 0.01, 0.005, 0.060)),
            dict(around=12),
            dict(divisions=1),
            dict(vertical=False),
            dict(rings=2.0),
            dict(start=-1),
            dict(span=0),
            dict(start=0.059),
            dict(span=1e-28),
            dict(axial=10**13),
            dict(divisions=2**70),
            dict(rings=np.uint64(2**60)),
            dict(offset=(torch.tensor(0.0, requires_grad=True), 0)),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                bonded_rod(**(ROD | bad))


class Grounded(unittest.TestCase):
    def test_restrictions(self):
        p = bonded_rod(**ROD, height=0.1, grounded=True, divisions=2, vertical=2, axial=8, rings=2)
        prepare = DefaultSolver().prepare_surfaces
        for other in (dict(ground=PerfectGround()), dict(modes=(8, 1)), dict(sheets=(p.surface,))):
            with self.assertRaisesRegex(ValueError, "grounded"):
                prepare(p, frequency_hz=1140e6, **other)
        with self.assertRaisesRegex(ValueError, "grounded"):
            prepare((p, Port(p.surface, p.drive)), frequency_hz=1140e6)
        with self.assertRaisesRegex(ValueError, "horizontal"):
            prepare(p, frequency_hz=1140e6).solve(shifts=((0, 0, 0.02),))

    def test_real_work_and_reciprocity(self):
        p = bonded_rod(**ROD, height=0.1, grounded=True, divisions=2, vertical=2, axial=8, rings=2)
        z = p.surface.xyz[:, :, 2]
        foot = (z == 0).sum(1) == 2
        labels = p.surface.mapping[foot][z[foot] != 0]
        self.assertEqual(len(set(abs(labels)) - {0}), 8)
        self.assertEqual((p.surface.mapping == 0).sum(), 16)
        pair = (p, p.with_drive(0.0225, 0.0075))
        system = DefaultSolver().prepare_surfaces(pair, frequency_hz=1140e6, order=8)
        low, high, mixed = system.solve_drives(((1, 0), (0, 1), (1, 0.75j)))
        y = torch.stack((low.current, high.current)).T
        torch.testing.assert_close(y, y.T, rtol=1e-10, atol=1e-13)
        torch.testing.assert_close(system.admittance_matrix(), y)
        self.assertGreater(torch.linalg.eigvalsh((y + y.mH) / 2).min(), 0)
        torch.testing.assert_close(mixed.current, y @ mixed.voltage)
        body = mixed.currents[0]
        physical = np.array([metal.drive(r) @ body.j.numpy() for r in pair])
        self.assertAlmostEqual(
            mixed.accepted_power.item(),
            np.vdot(mixed.voltage.numpy(), physical).real / 2,
            places=13,
        )
        self.assertGreater(abs(p.rim_current(high.currents[0])), 0.02)
        powers = mixed.power_split(order=12)
        self.assertEqual(powers.ground, 0)
        self.assertAlmostEqual((powers.radiated / mixed.accepted_power).item(), 1, delta=2e-5)
        # A separate illumination also catches a missing image or an
        # erroneous factor of two in the measurement or field direction.
        direction, pol = (0.6, 0, 0.8), (0.8, 0, -0.6)
        rx = system.solve(voltage=0, incident=(direction, pol))
        far = low.far_field([direction])[0]
        torch.testing.assert_close(
            0.8 * far[0] - 0.6 * far[2],
            -1j * low.k * ETA / (4 * pi) * rx.current[0],
            rtol=1e-8,
            atol=1e-11,
        )
        with self.assertRaisesRegex(ValueError, "upper"):
            high.far_field([[0, 0, -1]])
        with self.assertRaisesRegex(ValueError, "above"):
            high.near_field([[0, 0, 0]])


class FiniteScreen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The second measured mounting. Use few cells here to test the
        # boundary conditions cheaply. A finer study checks admittance.
        cls.rod = bonded_rod(
            **ROD,
            height=0.1,
            offset=CORNER,
            screen=0.780,
            screen_cells=5,
            divisions=2,
            vertical=2,
            axial=8,
            rings=3,
        )
        pair = (cls.rod, cls.rod.with_drive(0.0225, 0.0075))
        assembly = DefaultSolver().prepare_surfaces(pair, frequency_hz=1180e6, order=6)
        cls.low, cls.high = assembly.solve_drives(((1, 0), (0, 1)))

    def test_offset_reciprocity_and_power(self):
        y = torch.stack((self.low.current, self.high.current)).T
        torch.testing.assert_close(y, y.T, rtol=1e-10, atol=1e-13)
        self.assertGreater(torch.linalg.eigvalsh((y + y.mH) / 2).min(), 0)
        self.assertGreater(abs(self.rod.rim_current(self.high.currents[0])), 0.001)
        self.assertGreater(self.low.far_field([[0.6, 0, -0.8]]).abs().max(), 0.001)
        self.assertAlmostEqual(
            (self.low.radiated_power(order=24) / self.low.accepted_power).item(), 1, delta=1e-3
        )
