"""Fixed arclengths along a physical wire, independent of source and starting ring."""

from unittest import TestCase

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.axial import VoltageSpan
from antsolve.solvers.joint import Jacket, TubePath, align_jacket, round_dipole
from antsolve.solvers.joint import _coverage
from tests.joint.test_closed import square

A, B, EPS = 0.001, 0.0015, 2.3 - 0.01j


class CutLayout(TestCase):
    def test_three_intervals_inside_one_driven_panel(self):
        original = TubePath((0, 0, 0), (1, 0, 0)).line(0.1, 1, drive=True).port(A)
        ranges = ((0.002, 0.007), (0.010, 0.023), (0.08, 0.10))
        jacket = Jacket(B, EPS, intervals=ranges)
        refined = align_jacket(original, jacket)
        self.assertAlmostEqual(refined.surface.length @ refined.drive, 1.0)
        edges, spans, missing = _coverage._cuts(refined.surface, jacket)
        self.assertFalse(missing)
        np.testing.assert_allclose(edges[np.asarray(spans)], ranges, atol=1e-16)
        self.assertEqual(len(refined.drive), 6)
        self.assertEqual(align_jacket(refined, jacket).surface.panels, 6)

    def test_require_unambiguous_distances(self):
        tube = TubePath((0, 0, 0), (1, 0, 0)).line(0.1, 2).tube(A)
        for spans in (
            (),
            (0, 0.01),
            ((0, 0.01, 0.02),),
            ((-0.01, 0.03),),
            ((0.02, 0.01),),
            ((0, 0.11),),
            ((0, 0.02), (0.019, 0.03)),
            ((0, 0.02), (0.02, 0.03)),
            ((0, float("nan")),),
            ((0, torch.tensor(0.06, requires_grad=True)),),
        ):
            with self.subTest(spans=spans), self.assertRaises(ValueError):
                align_jacket(tube, Jacket(B, EPS, intervals=spans))
        for options in (dict(start=0), dict(end=0.01)):
            with self.assertRaisesRegex(ValueError, "midpoint"):
                align_jacket(tube, Jacket(B, EPS, intervals=((0, 0.01),), **options))
        with self.assertRaisesRegex(ValueError, "routed RoundTube"):
            DefaultSolver().solve_dipole(
                length=0.20,
                radius=A,
                feed=VoltageSpan(0.002),
                jacket=Jacket(B, EPS, intervals=((0, 0.01),)),
                frequency_hz=300e6,
            )


class PhysicalSleeves(TestCase):
    def test_load_one_arm_then_mirror_it(self):
        wire = round_dipole((0, 0, -0.20), (0, 0, 0.20), A, 0.01, arm=6, parts=2, m=0)
        left = Jacket(B, EPS, intervals=((0.012, 0.145),))
        right = Jacket(B, EPS, intervals=((0.255, 0.388),))
        port = align_jacket(align_jacket(wire, left), right)
        system = DefaultSolver().prepare_surfaces(port, frequency_hz=300e6, order=8)
        a, b = system.solve(jacket=left), system.solve(jacket=right)
        torch.testing.assert_close(a.current, b.current, rtol=2e-8, atol=1e-13)
        torch.testing.assert_close(a.jacket_losses, b.jacket_losses, rtol=2e-8, atol=1e-15)
        self.assertGreater(a.jacket_losses.item(), 0)
        self.assertGreater(abs(a.impedance - system.solve().impedance).item(), 0.01)
        # A jacket on both arms uses the same mesh and has a separate cache key.
        pair = Jacket(B, EPS, intervals=left.intervals + right.intervals)
        c = system.solve(jacket=pair)
        d = system.solve(jacket=Jacket(B, EPS, start=0.055, end=0.188))
        torch.testing.assert_close(c.current, d.current, atol=1e-13, rtol=1e-10)
        self.assertGreater(abs(a.impedance - c.impedance).item(), 0.01)

    def test_a_sleeve_spanning_the_periodic_ring_and_another_sleeve(self):
        def solve(cut, spans):
            wire = square(cut=cut).port(A, m=1, closed=True)
            length = wire.surface.length.sum()
            coat = Jacket(B, EPS, intervals=tuple((a * length, b * length) for a, b in spans))
            port = align_jacket(wire, coat)
            edges, intervals, missing = _coverage._cuts(port.surface, coat)
            self.assertFalse(missing)
            self.assertEqual(len(intervals), 2)
            self.assertEqual(intervals[-1][1] >= len(edges), cut == 2)
            return DefaultSolver().solve_surfaces(port, frequency_hz=500e6, order=8, jacket=coat)

        # The path origin moves by half the circumference, relative to
        # the fixed physical voltage source and the two pieces of plastic.
        a = solve(2, ((0, 0.05), (0.15, 0.22), (0.78, 1.0)))
        b = solve(6, ((0.28, 0.55), (0.65, 0.72)))
        torch.testing.assert_close(a.current, b.current, rtol=1e-8, atol=1e-13)
        torch.testing.assert_close(a.jacket_losses, b.jacket_losses, rtol=1e-8, atol=1e-15)
        torch.testing.assert_close(
            a.accepted_power,
            a.radiated_power(order=12) + a.dissipated_power(),
            rtol=1e-7,
            atol=1e-13,
        )
