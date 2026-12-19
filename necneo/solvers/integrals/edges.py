"""Endpoint-inclusive weak form for close wire pairs, in radians."""

import torch

from ..sinusoidal import _rule
from .moments import difference, source_moments
from .parallel import corner_separation


def basis(x):
    return torch.stack((torch.ones_like(x), x.sin(), -2 * (x / 2).sin().square()), -1)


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


def _points(delta, u, v, S, T, radius, order):
    """Quadrature nodes followed by the two receiver charges of each pair."""
    args = delta, u, v, S, T, radius
    i, mid, half = _panels(*(q.detach() for q in args))
    nodes, weights = _rule(order, S.device)
    local = half[:, None] * nodes
    fraction = mid[:, None] + local
    side = S.new_tensor([-1.0, 1.0])
    ends = side.repeat(len(S))
    ids = torch.cat(
        (i.repeat_interleave(order), torch.arange(len(S), device=S.device).repeat_interleave(2))
    )
    s = S[ids] * torch.cat((fraction.flatten(), ends))
    ds = S[ids] * torch.cat(((half[:, None] * weights).flatten(), torch.zeros_like(ends)))
    signs = torch.cat((torch.zeros_like(fraction.flatten()), ends))

    # Start at the nearest receiver tip. Subtract the dyadic fractions
    # before adding the Gauss node so a tiny distance retains its digits.
    choose = side[(fraction > 0).long()]
    offset = (mid[:, None] - choose) + local
    distance = S[ids] * torch.cat((offset.flatten(), torch.zeros_like(ends)))
    end_id = (torch.cat((choose.flatten(), ends)) > 0).long()
    tips = corner_separation(delta, u, v, S, T)
    d = tips[ids, end_id] + (distance[:, None] * u[ids])[:, None, :]
    return ids, s, ds, signs, d


def projection(ids, d, u, v, T, radius):
    """Axial coordinates and distances at receiver nodes given displacements from both source ends."""
    t = T[ids, None] * T.new_tensor([-1.0, 1.0])
    x = -(d * v[ids, None, :]).sum(-1)
    # Use the nearer source tip to form the perpendicular displacement.
    j = torch.arange(len(d), device=T.device)
    k = (x[:, 0].abs() > x[:, 1].abs()).long()
    perp = d[j, k] + x[j, k, None] * v[ids]
    p = t[j, k] - x[j, k]
    b2 = perp.square().sum(-1) + radius[ids].square()
    r = (d.square().sum(-1) + radius[ids, None].square()).sqrt()
    green = torch.exp(-1j * r) / r
    H = difference(torch.asinh(x / b2.sqrt()[:, None]))
    c = (u * v).sum(-1)[ids]
    return t, x, perp, p, b2, r, green, H, c


def weak_fields(ids, d, u, v, T, radius, analytic, *, caps=None):
    t, x, _, p, b2, r, green, H, c = projection(ids, d, u, v, T, radius)
    J, C, D = source_moments(x, p, b2, r, H, green, harmonics=True, analytic=analytic)
    # In the split weak form, leave the point charges at the two
    # receiver endpoints. The remaining nodes carry smooth moments.
    indices = slice(None) if caps is None else caps
    g = basis(t[indices])
    trace = difference(green[indices, :, None] * g)
    field = c[:, None] * torch.stack((J, D, C - J), -1)
    charge = torch.stack((torch.zeros_like(J), C, -D), -1)
    if caps is not None:
        trace = torch.cat((-charge[: caps.start], trace - charge[caps], -charge[caps.stop :]))
    else:
        trace = trace - charge
    return field, trace


def _edge_fields(ids, d, u, v, S, T, radius, analytic):
    """Integrate the four edges with the line moments in one batch.

    The last two points per pair already give the receiver edges. Append
    the source edges, interchanging axes and retaining the physical radius.
    """
    tips = slice(len(ids) - 2 * len(S), len(ids))
    flipped = -d[tips].unflatten(0, (-1, 2)).transpose(1, 2).flatten(0, 1)
    field, trace = weak_fields(
        torch.cat((ids, ids[tips] + len(S))),
        torch.cat((d, flipped)),
        torch.cat((u, v)),
        torch.cat((v, u)),
        torch.cat((T, S)),
        torch.cat((radius, radius)),
        analytic,
        caps=tips,
    )
    side = T.new_tensor([-1.0, 1.0])
    right = basis(T[:, None] * side) * side[:, None]
    boundary = -trace[len(ids) :].unflatten(0, (-1, 2)).mT @ right.to(trace.dtype)
    return field[: len(ids)], trace[: len(ids)], boundary


def edges(delta, u, v, S, T, radius, *, order=12, analytic=True, swap=True):
    """Integrate the four edges and all corner charges before testing the area.

    The analytic slopes include relative tilt and are intended for first
    derivatives on fixed meshes. Swap the axes to sample the shorter side.
    """
    # Integrate the shorter interval numerically. Keep the original radius.
    reverse = (S.detach() > T.detach()) & swap
    delta = torch.where(reverse[:, None], -delta, delta)
    u, v = torch.where(reverse[:, None], v, u), torch.where(reverse[:, None], u, v)
    S, T = torch.where(reverse, T, S), torch.where(reverse, S, T)
    ids, s, ds, signs, d = _points(delta, u, v, S, T, radius, order)

    field, trace, boundary = _edge_fields(ids, d, u, v, S, T, radius, analytic)
    f = basis(s)
    raw = (f * ds[:, None])[..., None] * field[:, None, :]
    df = torch.stack((torch.zeros_like(s), s.cos(), -s.sin()), -1)
    tested = df * ds[:, None] - f * signs[:, None]
    raw = raw + tested[..., None] * trace[:, None, :]
    # The final two nodes per pair are the large point-charge terms.
    value = boundary.index_add(0, ids, raw)
    return torch.where(reverse[:, None, None], value.mT, value)
