"""Extended thin-wire correction in the same local basis as the reduced kernel."""

import torch

from ...kernels import NEC2
from ..sinusoidal import K
from .edges import basis
from .source import potential
from .windows import points, radial


def slope(x):
    return K * torch.stack((torch.zeros_like(x), x.cos(), -x.sin()), -1)


def _terms(plan, g, pair, s, order):
    """Return D, B such that the projected incremental field is D - dB/ds.

    Integrate by parts in s before evaluating. This removes the third radial
    derivative from every extended end and preserves the true wire-end traces.
    """
    d, u, v, _, T, a, j = pair
    delta = d + s[:, None] * u
    z = (delta * v).sum(-1)
    perp = delta - z[:, None] * v
    rho = (perp.square().sum(-1) + a.square()).sqrt()
    p = (u * v).sum(-1)
    beta = (perp * u).sum(-1) / rho
    radius = g.radius[j]
    inner = rho < radius
    R = torch.where(inner, radius, rho)
    alpha = 0.25 * torch.where(inner, rho, radius).square()
    q = K**2 * alpha
    effective = potential(z, R, T, order)
    line = -q * effective
    if inner.any():
        # Only the extended line sees the exchanged radii.
        line[inner] = (
            line[inner] + effective[inner] - potential(z[inner], rho[inner], T[inner], order)
        )
    C = T.new_tensor([1.0, 0.0, -1.0])
    D = (K**2 * p * line)[:, None] * C
    B = 0
    for side in (-1, 1):
        t = side * T
        x = t - z
        l2 = x.square() + R.square()
        kl = K * l2.sqrt()
        G = torch.exp(-1j * kl) / l2.sqrt()
        H1 = -(1 + 1j * kl) * G / l2
        H2 = (3 * (1 + 1j * kl) - kl.square()) * G / l2.square()
        # Subtract the reduced GX terms at the actual distance. Outside the
        # source radius, take the difference algebraically before rounding.
        dfz = alpha * (R.square() * H2 + 2 * H1)
        dfr = alpha * rho * H2
        dsum = -q * rho * H1
        if inner.any():
            l0 = torch.hypot(x[inner], rho[inner])
            phase = torch.exp(-1j * K * l0)
            G0 = phase / l0
            dfz[inner] = dfz[inner] + (G[inner] - G0)
            dfr[inner] = 0.5 * rho[inner] * H1[inner] - G0 / rho[inner]
            dsum[inner] = -0.5 * rho[inner] * K**2 * G[inner] + 1j * K * phase / rho[inner]
        sign = side * plan.ek_ends[side][j]
        h = basis(K * t)
        B = B + (sign * dfz)[:, None] * h
        D = D + sign[:, None] * (
            (beta * dsum)[:, None] * (h - C)
            - (p * dfz + beta * x * dfr)[:, None] * slope(K * t)
            - (p * q * x * H1)[:, None] * C
        )
    return D, B


def correction(plan, g, pair, order=12):
    cuts = radial(pair, g.radius[pair.j])
    i, s, w = points(pair, order, cuts=cuts)
    S = pair.S
    owners = torch.arange(len(S), device=S.device)
    idx = torch.cat((i, owners, owners))
    at = torch.cat((s, -S, S))
    D, B = _terms(plan, g, pair.select(idx), at, order)
    f = basis(K * at)
    fp = slope(K * s)
    integrand = f[: len(s), :, None] * D[: len(s), None, :] + fp[:, :, None] * B[: len(s), None, :]
    boundary = f[len(s) :, :, None] * B[len(s) :, None, :]
    lo, hi = boundary.chunk(2)
    total = (lo - hi).index_add(0, i, w[:, None, None] * integrand)
    return 1j * NEC2.field_scale * total
