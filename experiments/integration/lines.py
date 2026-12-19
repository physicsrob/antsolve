"""Compare reductions of nearby segment pairs on identical receiver panels.

All reductions retain the point charges. The 'edges' variant evaluates both
pairs of edges analytically before integrating the area term. See lines.md.
"""

from math import pi

import torch

from necneo.solvers.sinusoidal import _rule

from .line_moments import difference, source_moments
from .parallel import corner_separation
from .quadrature import _panels, basis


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


def _regular(x, p, r, radial, c, H, J):
    """Traveling-wave residual after extracting the static source moment."""
    sn, co = p.sin(), p.cos()

    def wave(q):
        y = (r - q * x) / 2
        # exp(-iy) sinc(y) continues (exp(-2iy)-1)/(-2iy) through y=0.
        edge = (radial + q * c[:, None]) * torch.exp(-1j * y) * torch.sinc(y / pi)
        return (co + 1j * q * sn) * difference(edge)

    plus, minus = wave(1), wave(-1)
    static = c * H
    field = torch.stack(
        (c * J, sn * static - (plus - minus) / (2j), co * static - c * J - (plus + minus) / 2), -1
    )
    log_term = H[:, None] * torch.stack((torch.zeros_like(p), co, -sn), -1)
    return field, log_term


def _source_first(x, r, t, ell, c, J, green):
    """Elementary source endpoints apart from the derivative of the tip field."""
    a = (c[:, None] + ell[:, None] * x) * green
    b = 1j * ell[:, None] * r * green
    sn, co = t.sin(), t.cos()
    sine = -difference(a * co + b * sn)
    cosine = difference(a * sn - b * co)
    return torch.stack((c * J, sine, cosine - c * J), -1)


def _fields(ids, d, u, v, T, radius, form, analytic, *, caps=None):
    """Field and trace at receiver nodes given displacements from both source ends."""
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
    moments = source_moments(x, p, b2, r, H, green, harmonics=form == "weak", analytic=analytic)
    # In the split weak form, leave the point charges at the two
    # receiver endpoints. The remaining nodes carry smooth moments.
    indices = slice(None) if caps is None else caps
    g = basis(t[indices])
    trace = difference(green[indices, :, None] * g)
    if form == "weak":
        J, C, D = moments
        field = c[:, None] * torch.stack((J, D, C - J), -1)
        charge = torch.stack((torch.zeros_like(J), C, -D), -1)
        if caps is not None:
            trace = torch.cat((-charge[: caps.start], trace - charge[caps], -charge[caps.stop :]))
        else:
            trace = trace - charge
        return field, trace

    radial = (d * u[ids, None, :]).sum(-1) / r
    if form == "regular":
        field, log_term = _regular(x, p, r, radial, c, H, moments)
        trace = trace - log_term
    else:
        ell = (perp * u[ids]).sum(-1) / b2
        field = _source_first(x, r, t, ell, c, moments, green)
        if form == "source":
            gs = -(1 + 1j * r) * green * radial / r
            field = field - difference(gs[..., None] * g)
            trace = None
    return field, trace


def _edge_fields(ids, d, u, v, S, T, radius, analytic):
    """Integrate the four edges with the line moments in one batch.

    The last two points per pair already give the receiver edges. Append
    the source edges, interchanging axes and retaining the physical radius.
    """
    tips = slice(len(ids) - 2 * len(S), len(ids))
    flipped = -d[tips].unflatten(0, (-1, 2)).transpose(1, 2).flatten(0, 1)
    field, trace = _fields(
        torch.cat((ids, ids[tips] + len(S))),
        torch.cat((d, flipped)),
        torch.cat((u, v)),
        torch.cat((v, u)),
        torch.cat((T, S)),
        torch.cat((radius, radius)),
        "weak",
        analytic,
        caps=tips,
    )
    side = T.new_tensor([-1.0, 1.0])
    right = basis(T[:, None] * side) * side[:, None]
    boundary = -trace[len(ids) :].unflatten(0, (-1, 2)).mT @ right.to(trace.dtype)
    return field[: len(ids)], trace[: len(ids)], boundary


def line(delta, u, v, S, T, radius, *, order=14, form="regular", analytic=True, swap=True):
    """Use this as the near rule in pairs.integrate. All lengths in radians.

    The edges option evaluates every edge of the weak form analytically.
    Set analytic=False to differentiate the finite series with PyTorch.
    """
    if form not in ("weak", "source", "corners", "regular", "edges"):
        raise ValueError(f"unknown form {form!r}")
    # Integrate the shorter interval numerically. Keep the original radius.
    reverse = (S.detach() > T.detach()) & swap
    delta = torch.where(reverse[:, None], -delta, delta)
    u, v = torch.where(reverse[:, None], v, u), torch.where(reverse[:, None], u, v)
    S, T = torch.where(reverse, T, S), torch.where(reverse, S, T)
    ids, s, ds, signs, d = _points(delta, u, v, S, T, radius, order)

    if form == "edges":
        field, trace, boundary = _edge_fields(ids, d, u, v, S, T, radius, analytic)
    else:
        field, trace = _fields(ids, d, u, v, T, radius, form, analytic)
    f = basis(s)
    raw = (f * ds[:, None])[..., None] * field[:, None, :]
    if trace is not None:
        df = torch.stack((torch.zeros_like(s), s.cos(), -s.sin()), -1)
        tested = df * ds[:, None] - f * signs[:, None]
        raw = raw + tested[..., None] * trace[:, None, :]
    # Accumulate the other edge and area terms before adding the large
    # point charges at the last two nodes. This matters on short wires.
    initial = boundary if form == "edges" else raw.new_zeros(len(S), 3, 3)
    value = initial.index_add(0, ids, raw)
    return torch.where(reverse[:, None, None], value.mT, value)
