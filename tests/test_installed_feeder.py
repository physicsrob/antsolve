"""Drawing checks for both feeder routes and their floating support."""

from types import SimpleNamespace
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import ring_current
from antsolve.solvers.joint.feeder import pair_currents
from antsolve.solvers.joint.types import Currents
from examples.feeder_clearance import doublet, support
from examples.feedline_routes import CUT_Z, _cut_legs, build_case


class InstalledFeeder(unittest.TestCase):
    def test_direct_control_geometry_and_pair_orientation(self):
        port = doublet(2, m=2)
        wire = port.surface
        pipe = support(0.050, m=2, panels=40)

        def check(actual, expected):
            np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)

        check(wire.origin[0], (-10, -0.025, 15))
        check(wire.frame(wire.panels - 1, 1)[0], (10, 0.025, 15))
        check(pipe.origin[0], (0, 0.086, 2))
        check(pipe.frame(pipe.panels - 1, 1)[0], (0, 0.086, 14))
        check((wire.a, pipe.a), (0.001, 0.010))

        driven = np.flatnonzero(port.drive)
        check(wire.origin[driven[0]], (0, -0.020, 1))
        check(wire.frame(driven[-1], 1)[0], (0, 0.020, 1))
        check(wire.length[driven].sum(), 0.040)

        self.check_pair_at_seam(wire, 0, [(0, 18), (0, 8)])

    def test_offset_pair_at_panel_seam(self):
        for offset in (0.45, -0.45):
            port, _ = build_case(routed=True, offset=offset, level=2)
            self.check_pair_at_seam(port.surface, offset, [(0, 27), (0, 11)])

    def check_pair_at_seam(self, wire, offset, expected_legs):
        legs = _cut_legs(wire)
        self.assertEqual(legs, expected_legs)
        body = Currents(
            wire, torch.zeros(3, dtype=torch.float64),
            torch.arange(1, wire.n + 1, dtype=torch.float64) * (1 + 0.5j),
        )
        native = []
        for (_, section), sign in zip(legs, (1, -1), strict=True):
            panels = np.flatnonzero(wire.section == section)
            nearest = np.argmin(abs(wire.origin[panels, 2] - CUT_Z))
            panel = panels[nearest]
            np.testing.assert_allclose(
                wire.origin[panel], (offset, sign * 0.025, CUT_Z), atol=1e-12, rtol=0,
            )
            np.testing.assert_allclose(wire.tangent[panel], (0, 0, sign), atol=1e-12, rtol=0)
            native.append(sign * ring_current(body, panel, 0))

        pair = pair_currents(SimpleNamespace(currents=(body,)), *legs, [CUT_Z], direction=(0, 0, 1))
        torch.testing.assert_close(pair.first[0], native[0])
        torch.testing.assert_close(pair.second[0], native[1])

    def test_offset_limits(self):
        for invalid in (0, -2, 1e-16, 2, 3, np.inf, np.nan):
            with self.subTest(offset=invalid), self.assertRaises(ValueError):
                build_case(routed=True, offset=invalid)

        for offset in (1e-12, 1.999999):
            with self.subTest(offset=offset):
                port, _ = build_case(routed=True, offset=offset)
                wire = port.surface
                self.assertEqual(_cut_legs(wire), [(0, 27), (0, 11)])
                for sign, first in ((-1, 8), (1, 24)):
                    panels = np.flatnonzero((first <= wire.section) & (wire.section < first + 7))
                    center, tangent, _, _ = wire.frame(panels[:, None], np.linspace(0, 1, 9))
                    # Monotonic legs cannot cross themselves, and their y planes are distinct.
                    self.assertTrue((sign * tangent[..., 2] > 0).all())
                    np.testing.assert_allclose(center[..., 1], sign * 0.025, atol=1e-12, rtol=0)
                    self.assertTrue((sign * np.diff(center[:, 0, 2]) > 0).all())
                    np.testing.assert_allclose(
                        center[[0, -1], [0, -1], 2], (8 - sign * 6.3, 8 + sign * 6.3),
                        atol=1e-12, rtol=0,
                    )

    def test_offset_route_geometry(self):
        offset = 0.30
        port, (pipe,) = build_case(routed=True, installed=True, offset=offset)
        wire = port.surface
        direct = doublet().surface
        driven = np.flatnonzero(port.drive)
        angle = 2 * np.arctan(offset / 2)
        radius = (4 + offset**2) / (4 * offset)
        np.testing.assert_allclose(
            [wire.origin[0], wire.frame(wire.panels - 1, 1)[0],
             wire.origin[driven[0]], wire.frame(driven[-1], 1)[0]],
            [(-10, -0.025, 15), (10, 0.025, 15), (0, -0.020, 1), (0, 0.020, 1)],
            atol=1e-12,
        )
        self.assertAlmostEqual(wire.length[driven].sum(), 0.040)
        self.assertAlmostEqual(port.drive @ wire.length, 1)
        self.assertAlmostEqual(wire.length.sum() - direct.length.sum(), 8 * radius * angle - 8)

        mid, _, _, _ = wire.frame(np.arange(wire.panels), 0.5)
        transition_span = (3 < mid[:, 2]) & (mid[:, 2] < 13)
        left = np.flatnonzero(transition_span & (mid[:, 1] < 0))
        right = np.flatnonzero(transition_span & (mid[:, 1] > 0))
        a = wire.frame(left[:, None], [0, 0.5, 1])[0]
        b = wire.frame(right[::-1, None], [1, 0.5, 0])[0]
        spacing = np.broadcast_to((0, 0.050, 0), a.shape)
        np.testing.assert_allclose(b - a, spacing, atol=1e-12)
        self.assertAlmostEqual(a[..., 0].max(), offset)

        # Sample actual tube rings across bends and straights. The infinite
        # cylinder gives a lower bound for the finite pipe, attained at z=2.5.
        center, _, e1, e2 = wire.frame(np.arange(wire.panels)[:, None], np.linspace(0, 1, 9))
        theta = np.linspace(0, 2 * np.pi, 72, endpoint=False)
        rings = center[..., None, :] + wire.a * (
            np.cos(theta)[:, None] * e1[..., None, :] + np.sin(theta)[:, None] * e2[..., None, :]
        )
        gap = np.linalg.norm(rings[..., :2] - pipe.origin[0, :2], axis=-1) - pipe.a
        self.assertAlmostEqual(gap.min(), 0.050)
