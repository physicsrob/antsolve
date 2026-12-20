"""Independent checks of both parities and all angular phases on the passive tube."""

import unittest

import numpy as np

from experiments.bends import fields
from experiments.physics.coupled import pair

from .mast import HALF, K, RADIUS, Mast
from .tables import ETA


class Body(unittest.TestCase):
    def test_even_current_subspace(self):
        # Adding equal and opposite operators cancels the second tube.
        p = pair.Pair(length=2 * HALF, radius=RADIUS, hz=7.1e6, spacing=1.5)
        count = 12
        x = Mast(2 * count - 1, 2)
        a = x.matrix()
        basis = np.arange(x.size)
        u, v = x.split(basis)
        ix = np.concatenate((u[[0, 1, 3], ::2], v[[1, 3], 1::2])).ravel()
        sign = (-1.0) ** np.arange(len(ix))
        got = a[np.ix_(ix, ix)] * sign[:, None] * sign
        expected = sum(pair.moments(p, count, 2, s).matrix() for s in (-1, 1)) / 2
        delta = np.linalg.norm(got - expected) / np.linalg.norm(expected)
        self.assertLess(delta, 1e-9)

    def test_radiation_form(self):
        # A generic complex combination includes both parities, both
        # azimuthal phases and a free mean hoop mode.
        x = Mast(17, 2)
        a = x.matrix()
        theta, phi, w = fields.sphere(12)
        rng = np.random.default_rng(7)
        for family in ("all", "hoop"):
            c = rng.normal(size=(x.size, 2)) @ np.array([1, 1j])
            if family == "hoop":
                u, v = x.split(c)
                u[:] = 0
                v[1:] = 0
            power = np.vdot(c, a @ c).real / 2
            far = fields.field(K, x.elements(c, 0.4), theta, phi)
            self.assertLess(abs(fields.norm2(far, w) / (2 * ETA * power) - 1), 1e-8)


class Cross(unittest.TestCase):
    def test_loaded_impedance_derivative(self):
        from experiments.bends import geometry
        from .system import Doublet, Feed
        from . import reactions
        from .tables import number

        # A small hairpin with unequal legs and a drive across the bottom.
        path = geometry._Path((0, -0.025, 9.1), (0, 0, -1), (1, 0, 0))
        path.line(2.1, 5)
        path.arc(0.005, (0, 1, 0), 2)
        path.line(0.040, 2, drive=True)
        path.arc(0.005, (0, 0, 1), 2)
        path.line(1.7, 4)

        class Hairpin(Doublet):
            tube = path.tube(7.1e6)

        wire = Hairpin(angular=1, order=8)
        feed = Feed(wire, wire.matrix())
        rod = Mast(19, 1)
        block = rod.matrix()

        def response(gap):
            cross = wire.interaction(rod, gap, reactions.Rule())
            return feed.loaded(rod, block, cross, gap)

        h = 1e-5
        mid, lo, hi = (response(g) for g in (0.14, 0.14 - h, 0.14 + h))
        slope = (number(hi, "Z") - number(lo, "Z")) / (2 * h)
        dr = (hi["R"] - lo["R"]) / (2 * h)
        self.assertLess(abs(mid["dR"] / dr - 1), 1e-6)
        self.assertLess(abs(number(mid, "slope") / slope - 1), 1e-6)
        self.assertLess(mid["reaction_error"] / abs(number(mid, "delta")), 1e-8)
        self.assertLess(abs(mid["accepted_w"] / mid["radiated_w"] - 1), 1e-7)

    def test_complex_point_reaction(self):
        from scipy import sparse

        from . import reactions
        from .mast import KAPPA

        n, m = 21, 2
        obj = Mast(n, m)
        gap = 0.65
        xyz = np.array([[0.148, 0.015, 8.73]])
        maps = [sparse.csr_matrix(np.eye(4)[:, i : i + 1]) for i in range(4)]
        cs, sn = next(reactions._moments(obj, xyz, gap, reactions.Rule(), False))
        out = np.zeros((4, obj.size), complex)
        reactions._reduce(obj, maps, cs, sn, out)
        rng = np.random.default_rng(19)
        coeff = rng.normal(size=(obj.size, 2)) @ np.array([1, 1j])
        u, v = obj.split(coeff.copy())
        extra = 182
        pos, j = obj.elements(coeff, gap, extra=extra)
        count, around = n + extra, 2 * m + extra
        phi = 2 * np.pi * np.arange(around) / around
        theta = np.pi * (np.arange(count) + 0.5) / count
        v[0, 0], v[0, 1:] = 0, u[0]
        div = -np.cos(np.outer(theta, np.arange(n + 1))) @ v.T @ fields.modes(phi, m).T
        div = div.ravel() * np.pi * HALF / (KAPPA * count * around)
        r = np.linalg.norm(pos - xyz, axis=1)
        g = np.exp(-1j * K * r) / (4 * np.pi * r)
        expected = np.r_[g @ j, -g @ div]
        np.testing.assert_allclose(out @ coeff, expected, rtol=2e-8, atol=1e-12)

    def test_cross_radiation_and_slope(self):
        from experiments.bends import geometry, surface
        from . import reactions

        path = geometry._Path((0.2, -0.07, 7.35), (0, 0, 1), (1, 0, 0))
        path.line(1.2, 3)
        path.arc(0.08, (1, 0, 0), 2)
        path.line(0.7, 2)
        wire = path.tube(7.1e6)
        obj = Mast(13, 2)
        m = 1
        gap = 0.14
        a, da = reactions.mutual(wire, m, obj, gap)
        h = 0.00001
        (hi,) = reactions.mutual(wire, m, obj, gap + h, derivative=False)
        (lo,) = reactions.mutual(wire, m, obj, gap - h, derivative=False)
        self.assertLess(np.linalg.norm((hi - lo) / (2 * h) - da) / np.linalg.norm(da), 1e-7)
        rng = np.random.default_rng(67)
        x = rng.normal(size=(obj.size, 2)) @ np.array([1, 1j])
        y = rng.normal(size=(a.shape[1], 2)) @ np.array([1, 1j])
        v, _ = surface._maps(wire, m, True)
        panel = (v @ y).reshape(wire.n, 10)
        sol = surface.Solution(
            wire,
            panel[:, :6].reshape(wire.n, 2, 3),
            panel[:, 6:9] / wire.a,
            None,
            0j,
            len(y),
            0,
            panel[:, -1],
        )
        theta, phi, w = fields.sphere(12)
        f = fields.field(K, obj.elements(x, gap), theta, phi)
        g = fields.field(K, fields.elements(sol, order=12, around=16), theta, phi)
        common = np.sum(f.conj() * g, axis=1).real @ w / ETA
        reaction = np.vdot(x, a.real @ y).real
        self.assertLess(abs(common / reaction - 1), 1e-8)

        # Independently sample the complex reaction, including surface
        # divergence. A radiation check alone sees only the real operator.
        reference = _direct(sol, obj, x, gap)
        np.testing.assert_allclose(x @ a @ y, reference, rtol=2e-8)


def _direct(wire, obj, coeff, gap):
    from scipy.spatial.distance import cdist
    from .mast import KAPPA

    order, around = 8, 8
    xyz, j = fields.elements(wire, order=order, around=around)
    nodes, w = np.polynomial.legendre.leggauss(order)
    phi = 2 * np.pi * np.arange(around) / around
    azimuth = fields.modes(phi, 1)
    deriv = np.column_stack((np.zeros(around), -np.sin(phi), np.cos(phi)))
    axial = wire.axial[:, 1] - wire.axial[:, 0]
    change = axial @ azimuth.T + wire.tube.length[:, None] * (wire.hoop @ deriv.T)
    q = change[:, None, :] - 4 * nodes[None, :, None] * wire.bubble[:, None, None]
    charge = (q * w[None, :, None] / (2 * K * around)).ravel()

    # Resolve the axial near field on the support. Only every sixteenth
    # point around each ring is needed for this separated interaction.
    extra = 252
    pts, f = obj.elements(coeff, gap, extra=extra)
    pts, f = pts[::16], 16 * f[::16]
    count = obj.axial + extra
    phi = 2 * np.pi * np.arange(16) / 16
    theta = np.pi * (np.arange(count) + 0.5) / count
    u, v = obj.split(coeff.copy())
    v[0, 0], v[0, 1:] = 0, u[0]
    dq = -np.cos(np.outer(theta, np.arange(obj.axial + 1))) @ v.T @ fields.modes(phi, obj.angular).T
    d = dq.ravel() * np.pi * HALF / (KAPPA * count * 16)
    r = cdist(xyz, pts)
    g = np.exp(-1j * K * r) / (4 * np.pi * r)
    return 1j * ETA * K * (np.sum(j * (g @ f)) - charge @ (g @ d))
