"""Historical direct-integration control for the wire formulation study."""

from dataclasses import dataclass
from math import pi

import torch

from antsolve.kernels import NEC2, Geometry, Plan
from antsolve.solvers.sinusoidal import (
    K,
    _observation,
    _rule,
    _trial,
    _weighted_tests,
    means,
)


def _line(z, rho, h, x0, x1, r0, r1, order):
    """Integral of exp(-ikR)/R along a straight source segment in wavelengths."""
    # Integrate 1/R and the first three odd powers of R exactly. This leaves
    # a smooth remainder even for the 2 m segments of the 1 mm radius doublet.
    rho2 = rho.square()
    static = torch.asinh(x1 / rho) - torch.asinh(x0 / rho)
    i1 = (x1 * r1 - x0 * r0 + rho2 * static) / 2
    i3 = (x1 * r1**3 - x0 * r0**3 + 3 * rho2 * i1) / 4
    i5 = (x1 * r1**5 - x0 * r0**5 + 5 * rho2 * i3) / 6
    exact = static - K**2 / 2 * i1 + K**4 / 24 * i3 - K**6 / 720 * i5
    nodes, weights = _rule(order, z.device)
    r = ((h[:, None] * nodes - z[..., None]).square() + rho2[..., None]).sqrt()
    q = K * r
    q2 = q.square()
    real = q2 * (0.5 + q2 * (-1 / 24 + q2 / 720)) - 2 * torch.sin(q / 2).square()
    remainder = torch.complex(real, -torch.sin(q)) / r
    return exact + h * (remainder * weights).sum(-1)


def _response(g, i, s, source_order, *, image=False):
    """Pointwise reduced line field used only as a direct integration control.

    Test independently of the analytical pair assembly. The third current
    is cos(kt) - 1. Keep the tip terms even on open wires.
    """
    u = g.direction[i, None, None, :]
    src, v = g.center, g.direction
    if image:
        flip = src.new_tensor([1.0, 1.0, -1.0])
        src, v = src * flip, v * flip
    delta = g.center[i, None, None, :] - src + s[..., None, None] * u
    z = (v * delta).sum(-1)
    perp = delta - z[..., None] * v
    rho2 = perp.square().sum(-1) + g.radius[i, None, None].square()
    p = (u * v).sum(-1)
    b = (perp * u).sum(-1)
    h = g.length / 2
    sin, cos = torch.sin(K * h), torch.cos(K * h)
    cm1 = -2 * torch.sin(0.5 * K * h).square()
    x0, x1 = -h - z, h - z
    r0, r1 = (x0.square() + rho2).sqrt(), (x1.square() + rho2).sqrt()
    line = _line(z, rho2.sqrt(), h, x0, x1, r0, r1, source_order)
    a = K**2 * p * line
    bs = 0
    dc = -a
    for side, x, r in ((-1, x0, r0), (1, x1, r1)):
        phase = torch.exp(-1j * K * r)
        green = phase / r
        d = -(1 + 1j * K * r) * green / r.square()
        radial = green + x.square() * d
        a = a + side * (p * x - b) * d
        bs = bs + p * (sin * x * d - side * K * cos * green)
        bs = bs + b / rho2 * (sin * radial - side * K * cos * x * green)
        # Rearrange cos(kt)-1 before summation to avoid cancellation in the
        # short-segment limit. G + R² d = -ik exp(-ikR).
        dc = dc + p * (K * sin * green + side * cm1 * x * d)
        dc = dc + b / rho2 * (K * sin * x * green + side * (cm1 * radial - 1j * K * phase))
    scale = 1j * NEC2.eta / (4 * pi * K)
    return scale * torch.stack((a, bs, dc), -1)


def reactions(g, order=12, source_order=8, *, image=False):
    """Numerical integral of the line field on a receiver-only grid."""
    nodes, weights = _observation(g, order)
    tests = _weighted_tests(nodes, weights).mT.to(torch.complex128)
    n = len(nodes)
    tile = max(1, 32768 // (n * nodes.shape[1]))
    blocks = []
    for start in range(0, n, tile):
        rows = slice(start, start + tile)
        y = _response(g, rows, nodes[rows], source_order, image=image)
        blocks.append(torch.bmm(tests[rows], y.flatten(2)))
    return torch.cat(blocks).reshape(3 * n, 3 * n)


@dataclass(frozen=True)
class Solution:
    matrix: torch.Tensor
    rhs: torch.Tensor
    coeff: torch.Tensor
    abc: tuple[torch.Tensor, torch.Tensor, torch.Tensor]


def _system(plan, g, trial, testing, order, source_order):
    n = plan.n
    if testing == "center":
        s = torch.zeros_like(g.length[:, None])
        rhs = plan.voltage / g.length
        h = _response(g, slice(None), s, source_order)
        return h.reshape(n, 3 * n) @ trial.reshape(3 * n, n), rhs
    if testing != "galerkin":
        raise ValueError("expected 'center' or 'galerkin'")
    # Preserve the original free-space research comparison against direct
    # field integration, before reciprocal averaging of the two quadratures.
    h = reactions(g, order, source_order)
    t = trial.flatten(0, 1)
    return t.mH @ h @ t, means(g, trial).mH @ plan.voltage


def solve(plan: Plan, g: Geometry, *, testing="galerkin", order=12, source_order=8):
    """Reproduce the free-space study with center or direct integral testing.

    This free-space control predates analytical wire integration. It does
    not average the reciprocal pair of quadratures.
    """
    if plan.ground != -1 or plan.m.loads or plan.ek or plan.profile != NEC2 or plan.m.ge == 1:
        raise ValueError("expected ordinary, unloaded NEC-2 wires in free space")
    if g.length.ndim != 1 or not torch.all(g.radius == g.radius[0]):
        raise ValueError("expected a single geometry with uniform wire radius")
    trial = _trial(plan, g)
    matrix, rhs = _system(plan, g, trial, testing, order, source_order)
    coeff = torch.linalg.solve(matrix, rhs)
    center, b, c = (trial @ coeff).unbind(1)
    return Solution(matrix, rhs, coeff, (center - c, b, c))
