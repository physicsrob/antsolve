"""Select an integration rule independently for each ordered pair of wires."""

import torch

from .parallel import parallel
from .quadrature import basis, direct, weak

# The ratio bounds the half length divided by the distance to the other
# segment. Limit the electrical length too, since the field oscillates.
_RULES = ((4, 0.04, 0.11), (6, 0.14, 0.30), (9, 0.30, 0.35), (14, 0.50, 0.35))
_MAX_HALF = 0.35


def _translate(x):
    """Translate the three basis functions without changing any unknowns."""
    one, sn, cm = basis(x).unbind(-1)
    zero, co = torch.zeros_like(x), x.cos()
    entries = one, zero, zero, sn, co, sn, cm, -sn, co
    return torch.stack(entries, -1).unflatten(-1, (3, 3)).to(torch.complex128)


def _partitioned(delta, u, v, S, T, radius, endpoints, *, factor=1, near=weak):
    count_s, count_t = (factor * torch.ceil(x.detach() / _MAX_HALF).long() for x in (S, T))
    count = count_s * count_t
    i = torch.arange(len(S), device=S.device).repeat_interleave(count)
    index = torch.arange(len(i), device=S.device) - (count.cumsum(0) - count)[i]
    s, t = S[i] / count_s[i], T[i] / count_t[i]
    x = s * (2 * (index // count_t[i]) + 1 - count_s[i])
    y = t * (2 * (index % count_t[i]) + 1 - count_t[i])
    offset = delta[i] + x[:, None] * u[i] - y[:, None] * v[i]
    blocks = _short(offset, u[i], v[i], s, t, radius[i], endpoints, near=near)
    lifted = _translate(x) @ blocks @ _translate(y).mT
    return blocks.new_zeros((len(S), 3, 3)).index_add(0, i, lifted)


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

    for order, limit, size in _RULES:
        smooth = (larger <= (distance - smaller) * limit) & (larger <= size)
        evaluate(smooth, direct, 65536 // (order * order), order=order)
        remaining = remaining & ~smooth

    same = (dr == ds).all(-1) | (dr == -ds).all(-1)
    # Corner differences for cos(x)-1 lose small entries on very short or
    # very unequal spans. Explicitly weight the shorter interval in that case.
    endpoint = endpoints & same & (smaller >= 0.01) & (smaller >= larger / 8)
    evaluate(endpoint, parallel, 4096)
    evaluate(~endpoint, near, 128)
    return torch.cat(values)[torch.cat(ids).argsort()]


def integrate(delta, u, v, S, T, radius, *, endpoints=True, near=weak):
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
