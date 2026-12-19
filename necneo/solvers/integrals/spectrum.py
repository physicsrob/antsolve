"""Weyl integral for elevated wire reactions over homogeneous soil.

Use wavelengths, exp(+i omega t), and a contour descending from normal
incidence. Both the receiver and source transforms are analytic. No
point dipole or far-zone assumption enters the reflected reaction.
"""

from functools import partial
from math import ceil, pi, sqrt

import torch

from ...kernels import NEC2
from ..sinusoidal import K, _rule, sinc_minus_one
from .differentiation import replay

_BATCH = 65536


def _rise(x):
    s = x.clamp(0, 1)
    return s**3 * (10 + s * (-15 + 6 * s))


def _limits(g):
    # Bounds valid over the entire pair, even for vertical or tilted wires.
    half = g.length / 2
    z = g.center[:, 2]
    extent = half[:, None] + half
    height = z[:, None] + z
    xy = g.center[:, :2]
    # Bound the horizontal distance smoothly through vertical alignment.
    radius = g.radius[:, None] + g.radius
    span = ((xy[:, None] - xy).square().sum(2) + radius.square()).sqrt() + extent
    return height - extent, height + extent, span


def fraction(g):
    """Smooth overlap with the SOMNEC calculation, independent of other pairs."""
    low, _, span = _limits(g)
    # Keep the table and static image near the soil. At grazing incidence
    # the contour requires many angular samples. At large lateral ranges
    # its absolute condition number can grow like exp(2*pi*span).
    clearance = (24 * (g.radius[:, None] + g.radius)).clamp_min(0.25)
    elevated = _rise((low - clearance) / 0.15)
    steep = _rise((4 - span / low.clamp_min(0.25)) / 1.5)
    compact = _rise((2.25 - span) / 0.75)
    return elevated * steep * compact


def _grid(low, high, span, device, extra=0):
    """Truncate after 32 decay lengths beyond the horizontal growth bound."""
    stop = (32 + K * span) / (K * low)
    count = ceil(20 + 6 * sqrt(high / low) + (1.5 + 0.6 * K * span) * stop) + extra
    x, w = _rule(count, device)
    t = (x + 1) * (stop / 2)
    mu = 1 - 1j * t
    radial = (t.square() + 2j * t).sqrt()
    # Equal-spaced azimuth resolves the Fourier orders of the complex
    # horizontal plane wave, plus two orders from the polarizations.
    half = (10 + 0.75 * K * span * radial.abs()).ceil().long() + extra
    row = torch.arange(count, device=device).repeat_interleave(half)
    index = torch.arange(len(row), device=device) - (half.cumsum(0) - half)[row]
    angle = (pi / half[row].double()) * index
    weight = 0.5j * NEC2.eta * (stop / 2) * pi * w / half
    return mu[row], radial[row], angle.cos(), angle.sin(), weight[row]


def _moment(phase, h):
    """Three Fourier integrals divided by interval length, including at endfire."""
    center = sinc_minus_one(phase)
    plus, minus = sinc_minus_one(phase + h), sinc_minus_one(phase - h)
    return torch.stack((1 + center, 0.5j * (plus - minus), (plus + minus) / 2 - center), dim=-1)


def _field(center, direction, length, mu, v, x, y):
    def horizontal(a):
        return x * a[:, 0] + y * a[:, 1]

    h = K * length / 2
    cosine = horizontal(direction)
    phase = h * (v * cosine + mu * direction[:, 2])
    carrier = (-1j * K * (v * horizontal(center) + mu * center[:, 2])).exp()
    moment = (length * carrier)[..., None] * _moment(phase, h)
    te = x * direction[:, 1] - y * direction[:, 0]
    tm = mu * cosine - v * direction[:, 2]
    return (moment * te[..., None]).flatten(1), (moment * tm[..., None]).flatten(1)


def _block(nodes, eps, center, direction, length):
    mu, v, x, y, weight = (a[:, None] for a in nodes)
    soil = (eps - 1 + mu.square()).sqrt()
    rs = (mu - soil) / (mu + soil)
    rp = (eps * mu - soil) / (eps * mu + soil)
    e, p = _field(center, direction, length, mu, v, x, y)
    # Opposite azimuth interchanges testing and excitation. The TE unit
    # vector reverses. The downward TM vector equals the opposite upward one.
    s, t = _field(center, direction, length, mu, v, -x, -y)
    return e.mT @ (-weight * rs * s) + p.mT @ (weight * rp * t)


def _square(g, indices, eps, limits, extra):
    center = g.center[indices]
    origin = center.detach().mean(0) * center.new_tensor([1, 1, 0])
    arguments = center - origin, g.direction[indices], g.length[indices]
    nodes = _grid(*limits, center.device, extra)
    n = len(center)
    batch = max(1, _BATCH // n)
    reverse = (
        torch.is_grad_enabled()
        and any(a.requires_grad for a in arguments)
        and not any(torch.autograd.forward_ad.unpack_dual(a).tangent is not None for a in arguments)
    )
    matrix = 0
    for rays in zip(*(a.split(batch) for a in nodes)):
        evaluate = partial(_block, rays, eps)
        if reverse and len(nodes[0]) > batch:
            value = evaluate(*(a.detach() for a in arguments))
            matrix = matrix + replay(evaluate, value, *arguments)
        else:
            matrix = matrix + evaluate(*arguments)
    return matrix + matrix.mT


def _groups(center, i, j, low):
    """Keep horizontal exponential growth and the height range bounded per block."""
    middle = (center[i, :2] + center[j, :2]) / 2
    delta = middle - middle.amin(dim=0)
    levels = torch.log2(low / low.min()) / 2
    key = torch.column_stack((delta / 2, levels)).floor().long()
    _, group, counts = torch.unique(key, dim=0, return_inverse=True, return_counts=True)
    return group.argsort().split([size.item() for size in counts])


def matrix(g, eps, weight, *, extra=0):
    """Evaluate only the requested reciprocal blocks. Freeze the rule, never the integrand."""
    n = len(g.length)
    i, j = torch.where(weight.triu() > 0)
    if len(i) == 0:
        return g.center.new_zeros((3 * n, 3 * n), dtype=torch.complex128)
    low, high, span = (a.detach()[i, j] for a in _limits(g))
    groups = _groups(g.center.detach(), i, j, low)
    if len(groups) == 1 and len(i) == n * (n + 1) // 2:
        limits = low.min().item(), high.max().item(), span.max().item()
        return _square(g, slice(None), eps, limits, extra)

    blocks, order = [], []
    for rows in groups:
        limits = low[rows].min().item(), high[rows].max().item(), span[rows].max().item()
        ids, local = torch.unique(torch.stack((i[rows], j[rows])), return_inverse=True)
        m = len(ids)
        value = _square(g, ids, eps, limits, extra).view(m, 3, m, 3)
        blocks.append(value[local[0], :, local[1], :])
        order.append(rows)
    order = torch.cat(order)
    i, j = i[order], j[order]
    values = torch.cat(blocks)
    result = values.new_zeros((n, 3, n, 3))
    result[i, :, j, :] = values
    result[j, :, i, :] = values.mT
    return result.reshape(3 * n, 3 * n)
