"""A small, explicit change of basis for known, independent PEC cycles."""

from math import pi

import numpy as np
import torch

from antsolve.kernels import NEC2
from antsolve.solvers.integrals.edges import basis
from antsolve.solvers.sinusoidal import K

from .vector import circulation_rows


def weights(g, trial, q):
    """Spline coefficients for signed constant currents on the graph."""
    h = K * g.length / 2
    d = trial[:, 2].diagonal()
    return q / (1 + d * 2 * (h / 2).sin().square() / h.cos())[:, None]


class Split:
    """Use exact circulating currents and the remaining ordinary splines."""

    def __init__(self, op, cycles, anchors):
        # These studies have one unique chord per disjoint cycle. An
        # arbitrary spanning tree would need a separate independence test.
        assert op.loads is None and op.plan.ground == -1
        assert len(anchors) == cycles.shape[1]
        assert torch.linalg.matrix_rank(cycles[list(anchors)]) == len(anchors)
        self.op = op
        self.tree = tree = torch.tensor([i for i in range(op.plan.n) if i not in anchors])
        self.cycles = q = cycles.to(torch.complex128)
        self.rows = rows = circulation_rows(op.geometry, q)
        self.trial = trial = op.trial[:, :, tree]
        self.mean = torch.cat((q, op.mean[:, tree]), 1)
        cc = rows[:, ::3] @ q
        ct = rows @ trial.flatten(0, 1)
        tt = op.matrix[tree][:, tree]
        top = torch.cat((cc, ct), 1)
        bottom = torch.cat((ct.mT, tt), 1)
        self.z = torch.cat((top, bottom), 0)
        # Fixed reference length of one metre for all cases.
        s = (K / op.geometry.wavelength).sqrt()
        self.scale = torch.cat(((1 / s).expand(len(anchors)), s.expand(len(tree))))

    def matrix(self, load=None):
        z = self.z
        if load is not None:
            q = self.cycles
            zero = torch.zeros_like(q)
            exact = torch.stack((q, zero, zero), 1)
            trial = torch.cat((exact, self.trial), 2)
            z = load.galerkin(z, self.mean, trial)
        return self.scale[:, None] * z * self.scale

    def solve(self, voltage, load=None):
        rhs = self.mean.mT @ voltage
        scale = self.scale if rhs.ndim == 1 else self.scale[:, None]
        return scale * torch.linalg.solve(self.matrix(load), scale * rhs)

    def components(self, x):
        nc = self.cycles.shape[1]
        return self.cycles @ x[:nc], self.trial @ x[nc:]


def midpoint(op, cycle, current):
    """First leg, averaging both traces if the center lies at a cut."""
    a, b, x, y = next(op.cells.stations())
    phase = K * op.geometry.length[[a, b]] / 2 * torch.tensor([x, y], dtype=torch.float64)
    return (cycle[[a, b]] + (basis(phase) * current[[a, b]]).sum(1)).mean()


def radiation(g, cycle, current, order=8):
    """Integrate line-current power over the sphere, independently of Z."""

    def gauss(n):
        return tuple(torch.tensor(a) for a in np.polynomial.legendre.leggauss(n))

    t, w = gauss(6)
    z, wz = gauss(order)
    phi = torch.arange(2 * order, dtype=z.dtype) * (pi / order)
    cos = z.repeat_interleave(len(phi))
    phi = phi.repeat(len(z))
    sin = (1 - cos.square()).sqrt()
    rays = torch.stack((sin * phi.cos(), sin * phi.sin(), cos), 1)
    weights = wz.repeat_interleave(2 * order) * (pi / order)
    s = (g.length / 2)[:, None] * t
    ds = (g.length / 2)[:, None] * w
    pos = g.center[:, None] + s[..., None] * g.direction[:, None]
    phase = torch.expm1(1j * K * (rays @ pos.flatten(0, 1).mT))
    tree = (basis(K * s) * current[:, None]).sum(-1)
    vector = (ds * (cycle[:, None] + tree))[..., None] * g.direction[:, None]
    ordinary = (ds * tree).sum(1) @ g.direction.to(tree.dtype)
    transform = phase @ vector.flatten(0, 1) + ordinary
    transverse = transform - rays * (rays * transform).sum(1, keepdim=True)
    return NEC2.eta * (K / (4 * pi)) ** 2 / 2 * (weights @ transverse.abs().square().sum(1))
