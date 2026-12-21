"""Resolve one polarization mode and one wall mode explicitly to check the elimination."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose
import torch

from ...field.slab import soil
from ...field.slab.check import number
from . import study


class TestProjection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.wire = study.Doublet(level=1, angular=1)
        port = study.matched_port(cls.wire)
        cls.f = study.cylinder.drive(port)
        cls.n = len(cls.f)
        # Uniform axial current through both legs, including the 8 m cut.
        leg = np.zeros(cls.n)
        leg[: 3 * (port.surface.panels - 1) : 3] = 1
        cls.u = 1j * (cls.f + 0.02 * leg)
        cls.w = 0.45 * cls.f + 0.03 * leg
        cls.local = 1.0 + 0.4j
        cls.air = np.eye(cls.n) * (1 + 0.6j)
        cls.alpha = 0.1j

    def jacket(self):
        """Eliminate p from A H + u p = f + Bᵀ m, uᵀ H + L p = −wᵀ f."""
        u, w, local = self.u, self.w, self.local
        source = w @ self.f

        def recover(external):
            h = external.numpy()
            p = -(u @ h + source) / local
            metal = h - w[:, None] * p
            heat = 0.5 * local.real * abs(p) ** 2
            return torch.from_numpy(metal), torch.from_numpy(heat[None])

        return SimpleNamespace(
            impedance=torch.from_numpy(-np.outer(u, u) / local),
            excitation=torch.from_numpy((self.f + u * source / local)[:, None]),
            recover=recover,
        )

    def system(self, jacket):
        feed = study.Wire(self.wire, self.air.copy(), jacket)
        axes = (np.ones((1, 1)),) * 3
        sampler = SimpleNamespace(
            maps=lambda g, s, slope=False: (-axes[0], *axes[1:]) if slope else axes
        )
        direct = np.zeros((3, self.n), complex)
        direct[0] = 1.2j * self.f
        grid = SimpleNamespace(alpha=self.alpha, apply=np.zeros_like)
        reflection = SimpleNamespace(
            wall=SimpleNamespace(shift=0.0, averages=lambda grid: axes, xyz=np.zeros((1, 3))),
            wire=SimpleNamespace(
                n=self.n, xyz=np.zeros((self.n, 3)), points=lambda h: np.outer(h, [1, 0, 0])
            ),
            cross=direct / 6,
            derivative=direct / 3,
            self_term=np.zeros((3, 3)),
        )
        return study.Wall(feed, study.Coupling(sampler, direct), grid, reflection)

    def explicit(self, shift=0.0, *, loaded=True):
        """Solve for H, p and m together. B = 1.2j (1−y) f − 0.2j (1+2y) f."""
        a = np.zeros((self.n + 2, self.n + 2), complex)
        a[:-2, :-2] = self.air
        a[-2, :-2] = a[:-2, -2] = self.u
        a[-2, -2] = self.local
        if loaded:
            a[-1, :-2] = a[:-2, -1] = -1j * (1 - 1.6 * shift) * self.f
        a[-1, -1] = 1 / (self.alpha * (study.EPS - 1))
        x = np.linalg.solve(a, np.r_[self.f, -(self.w @ self.f), 0])
        h, p, m = x[:-2], x[-2], x[-1]
        j = h - self.w * p
        return 1 / (self.f @ j), h, j, p, m

    def test_distinct_currents(self):
        system = self.system(self.jacket())
        state = system.solve()
        z0, h0, j0, p0, _ = self.explicit(loaded=False)
        z, h, j, p, moment = self.explicit()
        assert_allclose(system.feed.j0, h0, atol=1e-14)
        assert_allclose(system.feed.metal0, j0, atol=1e-14)
        assert_allclose(state.current, h, atol=1e-14)
        assert_allclose(state.metal, j, atol=1e-14)
        assert_allclose(state.moment[0, 0], moment)
        assert_allclose(system.feed.z0, z0)
        assert_allclose(system.impedance(state), z)
        assert_allclose(system.reaction(state), z - z0, rtol=1e-10)
        step = 1e-5
        centered = (self.explicit(step)[0] - self.explicit(-step)[0]) / (2 * step)
        assert_allclose(system.slope(state), centered, rtol=1e-7)
        cuts = study.cuts(system.feed, state)
        for prefix, current in (("bare_", j0), ("", j)):
            assert_allclose(
                number(cuts, prefix + "D"), study.ring(system.feed.currents(current), 1)
            )

        # Air resistance is the identity. All outgoing power uses H. The isolated
        # material cell has no self field and hence no scattered power here.
        def outgoing(xyz, currents, soil, rule):
            watts = (
                0 if len(xyz) == 1 else 0.5 * np.vdot(currents[: self.n], currents[: self.n]).real
            )
            return watts * np.array([0.5, 0.3, 0.2])

        with patch.object(soil.radiation, "flux", outgoing):
            power = system.powers(state)
        for prefix, impedance, mode in (("bare_", z0, p0), ("", z, p)):
            assert_allclose(power[prefix + "feed_W"], (0.5 / impedance).real)
            assert_allclose(power[prefix + "jacket_W"], 0.5 * self.local.real * abs(mode) ** 2)
            self.assertLess(abs(power[prefix + "imbalance"]), 1e-12)

    def test_identity(self):
        system = self.system(None)
        state = system.solve()
        assert_allclose(state.current, state.metal)
        self.assertEqual(state.jacket_W, 0.0)
        self.assertEqual(system.impedance(state), 1 / (self.f @ state.current))
