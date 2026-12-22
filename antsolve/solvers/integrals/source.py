"""Line moments shared by EK, finite ground and restricted current elements."""

from functools import partial
from math import pi

import torch

from ...kernels import NEC2
from ...kernels.electric import electric
from ..sinusoidal import K, _rule, sinc_minus_one
from .edges import basis
from .differentiation import reaction
from .moments import source_moments

SCALE = 1j * NEC2.eta / (4 * pi)
EK_RATIO = 4 * pi * K * NEC2.field_scale / NEC2.eta


def _moment(z, rho, h, order, analytic, harmonics):
    near = ((z.detach().abs() + h.detach()).square() + rho.detach().square()) <= (1.75 / K) ** 2
    shape = (len(z), 3) if harmonics else (len(z),)
    out = z.new_empty(shape, dtype=torch.complex128)
    if near.any():
        p = K * z[near]
        x = K * h[near, None] * z.new_tensor([-1.0, 1.0]) - p[:, None]
        b = K * rho[near]
        y = torch.asinh(x / b[:, None])
        r = (x.square() + b[:, None].square()).sqrt()
        values = source_moments(
            x,
            p,
            b.square(),
            r,
            y[:, 1] - y[:, 0],
            torch.exp(-1j * r) / r,
            harmonics=harmonics,
            analytic=analytic,
        )
        out[near] = torch.stack(values, -1) if harmonics else values
    far = ~near
    if far.any():
        x, w = _rule(order, z.device)
        t = h[far, None] * x
        r = ((z[far, None] - t).square() + rho[far, None].square()).sqrt()
        weighted = torch.exp(-1j * K * r) / r * w
        if harmonics:
            phase = K * t
            functions = torch.stack((torch.ones_like(phase), phase.cos(), phase.sin()), -1)
            out[far] = h[far, None] * (weighted[..., None] * functions).sum(1)
        else:
            out[far] = h[far] * weighted.sum(-1)
    return out


def potential(z, rho, h, order=12, *, harmonics=False):
    """Integral of exp(-ikR)/R on a finite straight source in wavelengths.

    Optionally return the cosine and sine moments alongside J0. No artificial
    wire end is introduced into the EK, image or cutoff decisions.
    """
    fast = partial(_potential, order=order, analytic=True, harmonics=harmonics)
    full = partial(_potential, order=order, analytic=False, harmonics=harmonics)
    return reaction(fast, full, z, rho, h)


def _potential(z, rho, h, *, order, analytic, harmonics):
    if not (h.detach() > 0.35 / K).any():
        return _moment(z, rho, h, order, analytic, harmonics)
    count = (h.detach() * (K / 0.35)).ceil().long().clamp_min(1)
    i = torch.arange(len(h), device=h.device).repeat_interleave(count)
    j = torch.arange(len(i), device=h.device) - (count.cumsum(0) - count)[i]
    half = h[i] / count[i]
    offset = half * (2 * j + 1 - count[i])
    values = _moment(z[i] - offset, rho[i], half, order, analytic, harmonics)
    if harmonics:
        # Translate the phase of each subinterval to the original center.
        phase = K * offset
        j, c, d = values.unbind(-1)
        values = torch.stack(
            (j, c * phase.cos() - d * phase.sin(), d * phase.cos() + c * phase.sin()), -1
        )
    return values.new_zeros((len(h), *values.shape[1:])).index_add(0, i, values)


def charge_potential(g, q, radius, trace, order):
    """Line derivative plus the two signed end charges at a stepped junction."""
    delta = q[:, None] - g.center
    z = (delta * g.direction).sum(-1)
    rho = ((delta - z[..., None] * g.direction).square().sum(-1) + radius[:, None].square()).sqrt()
    half = (g.length / 2).expand_as(z)
    values = potential(z.flatten(), rho.flatten(), half.flatten(), order, harmonics=True)
    _, c, d = values.view(*z.shape, 3).unbind(-1)
    smooth = K * torch.stack((torch.zeros_like(c), c, -d), -1)
    x = half[..., None] * g.center.new_tensor([-1.0, 1.0]) - z[..., None]
    r = torch.hypot(x, rho[..., None])
    green = torch.exp(-1j * K * r) / r
    return smooth - (green[..., None] * trace).sum(-2)


def _short(z, rho, half, parallel, transverse, order):
    """Project the dyad on a short, well-separated interval.

    Differencing the unit and cosine source fields amplifies roundoff
    by 1/(kT)² at an open rim. Integrate cos(ks) − 1 directly there.
    """
    nodes, weights = _rule(order, z.device)
    s = half[:, None] * nodes
    dz = z[:, None] - s
    r2 = rho[:, None].square() + dz.square()
    r = r2.sqrt()
    q = K * r
    along = parallel[:, None]
    dot = dz * along + (transverse * rho)[:, None]
    dyad = (q.square() - 1 - 1j * q) * along + (3 + 3j * q - q.square()) * dz * dot / r2
    integrand = (SCALE / K) * torch.exp(-1j * q) * dyad / (r * r2)
    return half[:, None] * ((weights * integrand)[..., None] * basis(K * s)).sum(1)


def _project(plan, g, z, rho, T, j, p, beta, cutoff, order):
    """Line fields including optional endpoint and cutoff controls."""
    ext = plan is not None and plan.ek
    fields = electric(
        z,
        rho,
        T,
        False,
        cutoff,
        NEC2,
        radius=g.radius[j] if ext else None,
        ek_ends={side: flags[j] for side, flags in plan.ek_ends.items()} if ext else None,
        line_integral=lambda z, r, h: potential(z, r, h, order),
    )
    scale = 1 if ext else 1 / EK_RATIO
    if not ext and cutoff is not None:
        far = z.square() + rho.square() >= cutoff * cutoff
        scale = torch.where(far, torch.ones_like(rho), scale)
    one, sine, cosine = (-scale * (p * ez + beta * er) for ez, er in fields)
    return torch.stack((one, sine, cosine - one), -1)


def field(plan, g, pair, delta, w, *, cutoff=None, order=12):
    """Minus E projected along w for each of the three local currents.

    w may include a point-dependent complex reflection tensor. Coordinate
    projection uses the physical source tangent in both cases.
    """
    _, _, v, _, T, a, j = pair
    z = (delta * v).sum(-1)
    perp = delta - z[:, None] * v
    rho = (perp.square().sum(-1) + a.square()).sqrt()
    p = (w * v).sum(-1)
    beta = (perp * w).sum(-1) / rho
    if plan is not None and plan.ek:
        return _project(plan, g, z, rho, T, j, p, beta, cutoff, order)
    distance2 = z.square() + rho.square()
    short = (K * T < 0.05) & (16 * T.square() < distance2)
    if cutoff is not None:
        short &= distance2 < cutoff * cutoff
    if not short.any():
        return _project(plan, g, z, rho, T, j, p, beta, cutoff, order)
    if short.all():
        return _short(z, rho, T, p, beta, order)
    # The two rules apply on disjoint intervals. Do not build an entire
    # line-field graph just to discard it for well-separated short wires.
    rest = ~short
    out = z.new_empty((len(z), 3), dtype=torch.complex128)
    out[short] = _short(z[short], rho[short], T[short], p[short], beta[short], order)
    out[rest] = _project(
        plan, g, z[rest], rho[rest], T[rest], j[rest], p[rest], beta[rest], cutoff, order
    )
    return out


def element(pair, order=12):
    """Receiver integral of a centered dipole, by interchanging source and test."""
    d, u, v, S, T, a, j = pair
    reverse = type(pair)(-d, v, u, T, S, a, j)
    value = field(None, None, reverse, -d, v, order=order)
    moment = torch.stack((2 * T, torch.zeros_like(T), 2 * T * sinc_minus_one(K * T)), -1)
    # current_element uses eta/(2*k**2) in place of eta/(4*pi*k).
    return (2 * pi / K) * value[:, :, None] * moment[:, None, :]
