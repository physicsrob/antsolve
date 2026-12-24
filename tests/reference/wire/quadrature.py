"""Quadrature for pairs with a smooth field or a localized near interaction."""

from functools import partial

import torch

from antsolve.solvers.integrals import pairs
from antsolve.solvers.integrals.edges import _panels, basis
from antsolve.solvers.integrals.parallel import corner_green, harmonics, moments
from antsolve.solvers.sinusoidal import _rule


def _potential(start, v, T, radius, degree, corners):
    """Potentials of current and derivative including both endpoint charges."""
    z = (start * v).sum(-1, keepdim=True)
    b2 = (start - z * v).square().sum(-1, keepdim=True) + radius[:, None].square()
    t = T[:, None] * T.new_tensor([-1.0, 1.0])
    x = t - z
    r = (x.square() + b2).sqrt()
    p, _, w = moments(x, b2, r, degree)
    c, d = harmonics(x, r, w, torch.exp(1j * z), degree)
    p, c, d = (x[:, 1] - x[:, 0] for x in (p, c, d))
    current = torch.stack((p, d, c - p), -1)
    charge = torch.stack((torch.zeros_like(p), c, -d), -1)
    # The last two rows per pair are receiver charges, evaluated in Cartesian coordinates.
    interior = r[: -2 * len(corners)]
    green = torch.cat((torch.exp(-1j * interior) / interior, corners.flatten(0, 1)))
    ends = basis(t) * green[..., None]
    return current, charge + (ends[:, 0] - ends[:, 1])


def weak(delta, u, v, S, T, radius, *, order=14, degree=32):
    """Integrate by parts on both axes, then quadrature only along the receiver."""
    reverse = S.detach() > T.detach()
    # Interchange integration axes only. The kernel still uses the original
    # receiver radius, even when the physical wire radii differ.
    delta = torch.where(reverse[:, None], -delta, delta)
    u, v = torch.where(reverse[:, None], v, u), torch.where(reverse[:, None], u, v)
    S, T = torch.where(reverse, T, S), torch.where(reverse, S, T)
    args = delta, u, v, S, T, radius
    i, mid, half = _panels(*(q.detach() for q in args))
    x, w = _rule(order, delta.device)
    # Freeze the panel fractions only. The positions and ds vary with S.
    nodes = mid[:, None] + half[:, None] * x
    weights = half[:, None] * w
    ids = torch.cat(
        (i.repeat_interleave(order), torch.arange(len(S), device=S.device).repeat_interleave(2))
    )
    ends = S.new_tensor([-1.0, 1.0]).repeat(len(S))
    s = S[ids] * torch.cat((nodes.flatten(), ends))
    scale = S[ids] * torch.cat((weights.flatten(), torch.zeros_like(ends)))
    start = delta[ids] + s[:, None] * u[ids]
    corners = corner_green(*args)
    current, charge = _potential(start, v[ids], T[ids], radius[ids], degree, corners)
    left = basis(s)
    derivative = torch.stack((torch.zeros_like(s), s.cos(), -s.sin()), -1)
    trace = torch.cat((torch.zeros_like(nodes.flatten()), ends))
    df = derivative * scale[:, None] - left * trace[:, None]
    p = (u * v).sum(-1)
    f = left * (scale * p[ids])[:, None]
    raw = f[..., None] * current[:, None, :] - df[..., None] * charge[:, None, :]
    result = raw.new_zeros(len(S), 3, 3).index_add(0, ids, raw)
    return torch.where(reverse[:, None, None], result.mT, result)


integrate = partial(pairs.integrate, near=weak)
