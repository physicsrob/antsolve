"""Refinement keeps the same conductor, electrode spans and port identities."""

from dataclasses import replace
from unittest import TestCase
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import Jacket, Port, align_jacket, subdivide_tube
from tests.joint.test_closed import square
from tests.joint.test_doublet import antenna
from tests.joint.test_round import elbow


class PanelCuts(TestCase):
    def test_every_child_stays_on_the_parent_including_bends(self):
        port = elbow()
        tube = port.surface
        counts = np.arange(1, tube.panels + 1)
        sensor = Port(tube, np.linspace(-3, 2, tube.panels))
        source, pick = subdivide_tube([port, sensor], counts)
        refined = source.surface
        self.assertIs(refined, pick.surface)
        self.assertEqual(refined.panels, counts.sum())
        self.assertFalse(refined.closed)
        ids = np.repeat(np.arange(tube.panels), counts)
        for before, after in ((port, source), (sensor, pick)):
            self.assertFalse(after.drive.flags.writeable)
            np.testing.assert_array_equal(before.drive[ids], after.drive)
            self.assertAlmostEqual(after.drive @ refined.length, before.drive @ tube.length)
        np.testing.assert_array_equal(tube.section[ids], refined.section)
        local = np.concatenate([np.arange(n) for n in counts])
        for u in (0, 0.3, 1):
            old = tube.frame(ids, (local + u) / counts[ids])
            new = refined.frame(np.arange(refined.panels), u)
            for a, b in zip(old, new, strict=True):
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-15)
        self.assertFalse(refined.origin.flags.writeable)
        self.assertFalse(np.shares_memory(tube.length, refined.length))

    def test_uniform_refinement_matches_an_independent_closed_path(self):
        loop = square().port(0.0009, m=1, closed=True)
        expected = square(refine=3).port(0.0009, m=1, closed=True)
        for result in (subdivide_tube(loop, 3), subdivide_tube(loop, torch.tensor(3))):
            self.assertTrue(result.surface.closed)
            np.testing.assert_array_equal(result.drive, expected.drive)
            for key in ("origin", "length", "tangent", "curvature", "section", "joint"):
                np.testing.assert_allclose(
                    getattr(result.surface, key), getattr(expected.surface, key), atol=1e-14
                )
        self.assertEqual(subdivide_tube(loop.surface).panels, 2 * loop.surface.panels)

    def test_local_cuts_on_both_legs_after_jacket_alignment(self):
        original = antenna(drive_span=0.02)
        spec = Jacket(0.0015, 2.3, intervals=[(1.234, 43.0)])
        port = align_jacket(original, spec)
        tube = port.surface
        z = tube.frame(np.arange(tube.panels), 0.5)[0][:, 2]
        factors = np.where((1.3 <= z) & (z <= 4.2), 4, 1)
        fine = subdivide_tube(port, factors)
        self.assertIs(type(fine), type(original))
        self.assertEqual(fine.legs(), original.legs())
        self.assertGreater(fine.surface.panels, tube.panels)
        self.assertEqual(align_jacket(fine, spec).surface.panels, fine.surface.panels)
        self.assertAlmostEqual(fine.drive @ fine.surface.length, 1.0)
        self.assertAlmostEqual(fine.surface.length.sum(), original.surface.length.sum())
        np.testing.assert_array_equal(
            fine.surface.origin[fine.drive != 0], tube.origin[port.drive != 0]
        )

    def test_rejects_invalid_counts_before_allocation(self):
        port = elbow()
        n = port.surface.panels
        for bad in (
            0,
            -1,
            True,
            2.0,
            [1] * (n + 1),
            [True] + [1] * (n - 1),
            [2] * n + [0],
            [2**128] * n,
            torch.ones(n, requires_grad=True),
            torch.ones((1, n), dtype=torch.int64),
            np.full(n, np.iinfo(np.uint64).max, dtype=np.uint64),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                subdivide_tube(port, bad)
        with patch("antsolve.solvers.joint._subdivide.np.repeat", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "panels after subdivision"):
                subdivide_tube(port, 32768)

    def test_cannot_mix_conductors_or_drop_a_drive(self):
        port = elbow()
        with self.assertRaisesRegex(ValueError, "share"):
            subdivide_tube((port, elbow()))
        with self.assertRaisesRegex(ValueError, "gradient"):
            subdivide_tube(replace(port, drive=port.drive[:-1]), 1)
        with self.assertRaises(TypeError):
            subdivide_tube([])
