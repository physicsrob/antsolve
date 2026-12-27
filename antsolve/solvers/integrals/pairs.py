"""Select an integration rule independently for each ordered pair of wires."""

from functools import partial
from math import pi

import torch

from ...kernels import NEC2
from ..sinusoidal import _rule
from ._cpu import eligible
from .differentiation import replay
from .edges import basis, edges
from .parallel import parallel

# The ratio bounds the half length divided by the distance to the other
# segment. Limit the electrical length too, since the field oscillates.
_RULES = ((4, 0.04, 0.11), (6, 0.14, 0.30), (9, 0.30, 0.35), (14, 0.50, 0.35))
_MAX_HALF = 0.35
_PANEL_PAIRS = 32768
# Reverse mode over this many Gauss samples of one order keeps no quadrature
# grid. Each tile of samples is evaluated again when its gradient is needed.
_REPLAY_SAMPLES = 1 << 21
_REPLAY_TILE = 131072


def _grid(delta, u, v, S, T, radius, order):
    """Basis weights, direction cosine, squared range and axial projections."""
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
    return left, right, p, r2, (ud + s - p * t) * (vd - t + p * s)


def direct(delta, u, v, S, T, radius, *, order):
    """Tensor product Gauss rule for well separated pairs."""
    left, right, p, r2, axial = _grid(delta, u, v, S, T, radius, order)
    proj = axial / r2
    r = r2.sqrt()
    kernel = (torch.exp(-1j * r) / (r2 * r)) * torch.complex(
        p * (r2 - 1) + proj * (3 - r2), (3 * proj - p) * r
    )
    return left.mT.to(kernel.dtype) @ kernel @ right.to(kernel.dtype)


def _translate(x):
    """Translate the three basis functions without changing any unknowns."""
    one, sn, cm = basis(x).unbind(-1)
    zero, co = torch.zeros_like(x), x.cos()
    entries = one, zero, zero, sn, co, sn, cm, -sn, co
    return torch.stack(entries, -1).unflatten(-1, (3, 3)).to(torch.complex128)


def _partitioned(delta, u, v, S, T, radius, endpoints, *, factor=1, near=edges):
    count_s, count_t = (factor * torch.ceil(x.detach() / _MAX_HALF).long() for x in (S, T))
    count = count_s * count_t
    stop = count.cumsum(0)
    total = stop[-1].item()
    # One original pair can own more panels than fit in a single batch.
    # Preserve the receiver-major ordering, including across batch edges.
    result = delta.new_zeros((len(S), 3, 3), dtype=torch.complex128)
    for begin in range(0, total, _PANEL_PAIRS):
        labels = torch.arange(begin, min(begin + _PANEL_PAIRS, total), device=S.device)
        i = torch.searchsorted(stop, labels, right=True)
        index = labels - (stop[i] - count[i])
        s, t = S[i] / count_s[i], T[i] / count_t[i]
        x = s * (2 * (index // count_t[i]) + 1 - count_s[i])
        y = t * (2 * (index % count_t[i]) + 1 - count_t[i])
        offset = delta[i] + x[:, None] * u[i] - y[:, None] * v[i]
        blocks = _short(offset, u[i], v[i], s, t, radius[i], endpoints, near=near)
        lifted = _translate(x) @ blocks @ _translate(y).mT
        result.index_add_(0, i, lifted)
    return result


def _short(delta, u, v, S, T, radius, endpoints, *, near):
    args = delta, u, v, S, T, radius
    d, dr, ds, s, t, a = (q.detach() for q in args)
    distance = (d.square().sum(-1) + a.square()).sqrt()
    larger, smaller = torch.maximum(s, t), torch.minimum(s, t)
    remaining = torch.ones_like(S, dtype=torch.bool)
    ids, values = [], []

    def evaluate(mask, fn, batch, **kwargs):
        i = (remaining & mask).nonzero().flatten()
        if len(i):
            ids.append(i)
            for chunk in i.split(batch):
                values.append(fn(*(q[chunk] for q in args), **kwargs))

    def recorded(mask, order):
        """Large plain reverse mode: one gather and one split, then detached tiles."""
        samples = order * order
        if len(S) * samples < _REPLAY_SAMPLES or not torch.is_grad_enabled():
            return False
        if not any(q.requires_grad for q in args) or not eligible(args):
            return False
        i = (remaining & mask).nonzero().flatten()
        if not len(i) or len(i) * samples < _REPLAY_SAMPLES:
            return False
        rule = partial(direct, order=order)
        rows = (q[i] for q in args)
        ids.append(i)
        for tile in zip(*(q.split(max(1, _REPLAY_TILE // samples)) for q in rows), strict=True):
            with torch.no_grad():
                value = rule(*tile)
            values.append(replay(rule, value, *tile))
        return True

    for order, limit, size in _RULES:
        smooth = (larger <= (distance - smaller) * limit) & (larger <= size)
        if not recorded(smooth, order):
            evaluate(smooth, direct, 65536 // (order * order), order=order)
        remaining = remaining & ~smooth

    same = (dr == ds).all(-1) | (dr == -ds).all(-1)
    # Corner differences for cos(x)-1 lose small entries on very short or
    # very unequal spans. Explicitly weight the shorter interval in that case.
    endpoint = endpoints & same & (smaller >= 0.01) & (smaller >= larger / 8)
    evaluate(endpoint, parallel, 4096)
    evaluate(~endpoint, near, 128)
    return torch.cat(values)[torch.cat(ids).argsort()]


def integrate(delta, u, v, S, T, radius, *, endpoints=True, near=edges):
    """Ordered dimensionless reactions for a batch of physical wire pairs.

    Inputs have shapes (pairs, 3) for centers' differences and unit tangents,
    and (pairs,) for half lengths and receiver radius. All lengths in radians.
    Set endpoints=False to measure graded receiver quadrature on aligned pairs.
    Supply near to change only the rule for nearby pairs needing quadrature.
    """
    if not len(S):
        return S.new_empty((0, 3, 3), dtype=torch.complex128)
    sizes = torch.stack((S.detach(), T.detach(), radius.detach()))
    if not ((sizes > 0) & torch.isfinite(sizes)).all():
        raise ValueError("half lengths and radii must be positive and finite")
    long = torch.maximum(S.detach(), T.detach()) > _MAX_HALF
    if not long.any():
        return _short(delta, u, v, S, T, radius, endpoints, near=near)
    args = delta, u, v, S, T, radius
    i, j = long.nonzero().flatten(), (~long).nonzero().flatten()
    large = _partitioned(*(q[i] for q in args), endpoints=endpoints, near=near)
    if not len(j):
        return large
    small = _short(*(q[j] for q in args), endpoints=endpoints, near=near)
    return torch.cat((large, small))[torch.cat((i, j)).argsort()]


def _radiation(delta, u, v, S, T, radius):
    """Smooth radiation kernel through order (kR)^8, for kR <= 0.1.

    The imaginary part of the electric dyadic involves subtracting two
    terms proportional to 1/R². Its negative is exactly the projection
    of (I + grad grad) sinc(R), with R and all coordinates in radians.
    Differentiate the series before integration to retain tiny loop losses.
    """
    left, right, p, x, axial = _grid(delta, u, v, S, T, radius, 4)
    alpha = 2 / 3 + x * (-2 / 15 + x * (1 / 140 + x * (-1 / 5670 + x / 399168)))
    beta = 1 / 15 + x * (-1 / 210 + x * (1 / 7560 - x / 498960))
    kernel = p * alpha + axial * beta
    return left.mT @ kernel @ right


def _stable(rule, pair, radius):
    blocks = rule(*pair, radius)
    delta, _, _, S, T = pair
    room = 0.1 - S - T - radius
    use = torch.where((room > 0) & (delta.square().sum(-1) < room.square()))[0]
    if not len(use):
        return blocks
    radiation = torch.cat([_radiation(*(x[i] for x in pair), radius[i]) for i in use.split(2048)])
    return torch.complex(blocks.real, blocks.imag.index_copy(0, use, -radiation))


def ordered(g, i, j, rule=integrate, *, image=False):
    """Forward and reverse local interactions in the same basis order."""
    k = NEC2.two_pi
    radius = k * g.radius
    center, direction = g.center, g.direction
    if image:
        flip = center.new_tensor([1.0, 1.0, -1.0])
        center, direction = center * flip, direction * flip
    h = k / 2 * g.length
    pair = k * (g.center[i] - center[j]), g.direction[i], direction[j], h[i], h[j]
    blocks = _stable(rule, pair, radius[i])
    # Reverse the integral by interchanging basis indices. Use the same
    # integration order in both directions, including for a perfect image.
    # A variable radius needs both evaluations even at equal primal values.
    if radius.requires_grad or torch.autograd.forward_ad.unpack_dual(radius).tangent is not None:
        reverse = _stable(rule, pair, radius[j])
    elif torch.all(radius == radius[0]):
        reverse = blocks
    else:
        # Different conductors can have different radii without requiring
        # two integrals for every pair on each individual conductor.
        other = torch.where(radius[i] != radius[j])[0]
        reverse = blocks
        if len(other):
            correction = _stable(rule, tuple(q[other] for q in pair), radius[j[other]])
            reverse = blocks.index_copy(0, other, correction)
    return blocks, reverse


def reactions(g, rule=integrate, *, image=False):
    """Return local reactions in ohms, before testing and junction correction."""
    n = len(g.length)
    i, j = torch.triu_indices(n, n, device=g.center.device)
    blocks, reverse = ordered(g, i, j, rule, image=image)
    square = blocks.new_empty((n, n, 3, 3))
    square[i, j] = blocks
    square[j, i] = reverse.mT
    return (1j * NEC2.eta / (4 * pi)) * square.transpose(1, 2).reshape(3 * n, 3 * n)
