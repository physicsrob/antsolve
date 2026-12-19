"""Quadrature for pairs with a smooth field or a localized near interaction."""

import torch

from necneo.solvers.sinusoidal import _rule

from .parallel import corner_green, harmonics, moments


def basis(x):
    return torch.stack((torch.ones_like(x), x.sin(), -2 * (x / 2).sin().square()), -1)


def direct(delta, u, v, S, T, radius, *, order):
    """Tensor product Gauss rule for well separated pairs."""
    nodes, weights = _rule(order, delta.device)
    s, t = S[:, None] * nodes, T[:, None] * nodes
    left = basis(s) * (S[:, None] * weights)[..., None]
    right = basis(t) * (T[:, None] * weights)[..., None]
    s, t = s[..., None], t[:, None, :]
    ud = (delta * u).sum(-1)[:, None, None]
    vd = (delta * v).sum(-1)[:, None, None]
    p = (u * v).sum(-1)[:, None, None]
    d2 = (delta.square().sum(-1) + radius.square())[:, None, None]
    r2 = d2 + s * (s + 2 * ud) + t * (t - 2 * vd) - (2 * p * s) * t
    proj = (ud + s - p * t) * (vd - t + p * s) / r2
    r = r2.sqrt()
    kernel = (torch.exp(-1j * r) / (r2 * r)) * torch.complex(
        p * (r2 - 1) + proj * (3 - r2), (3 * proj - p) * r
    )
    return left.mT.to(kernel.dtype) @ kernel @ right.to(kernel.dtype)


def _panels(delta, u, v, S, T, radius):
    """Bisect near projected ends and closest approach. Return fractional panels."""
    i = torch.arange(len(S), device=S.device)
    mid, half = torch.zeros_like(S), torch.ones_like(S)
    angle2 = (u - (u * v).sum(-1, keepdim=True) * v).square().sum(-1)
    pieces = []
    while len(i):
        center = delta[i] + (S[i] * mid)[:, None] * u[i]
        z = (center * v[i]).sum(-1)
        line2 = (center - z[:, None] * v[i]).square().sum(-1) + radius[i].square()
        tip2 = line2 + (z.abs() - T[i]).square()
        width2 = (S[i] * half).square()
        split = (width2 > 0.36 * tip2) | (width2 * angle2[i] > 0.36 * line2)
        pieces.append((i[~split], mid[~split], half[~split]))
        i, mid, half = i[split], mid[split], half[split] / 2
        if (mid + half == mid).any():
            raise ArithmeticError("panel width below floating-point resolution")
        i, mid, half = i.repeat(2), torch.cat((mid - half, mid + half)), half.repeat(2)
    return tuple(torch.cat(x) for x in zip(*pieces))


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
