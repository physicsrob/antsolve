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
_TILE = 32  # Fewest receiver intervals per strip of a partial matrix product.
# On the CPU, a block whose ordinary batch has under _ROWS rays takes _WIDE.
_WIDE, _ROWS = 196608, 256
# On the CPU, large blocks are also divided by horizontal span.
_LARGE, _SMALL, _DEPTH = 900, 64, 3  # Pairs to try a division, to keep a part, and levels.
_CUTS = 0.15, 0.35, 0.55, 0.80  # Candidate thresholds as shares of the span range.


def _rays(n, total, device):
    """Rays per batch for n intervals, from sizes and the device alone.

    A batch holds its fields, and under a replay their graph, for one
    batch at a time: about 1.5 kB per ray and interval, so 0.1 GiB at
    _BATCH and 0.3 GiB at _WIDE, however large the block. The wide batch
    is taken only by blocks of many intervals, whose few rays per batch
    make short matrix products, and only if the rays still fill more than
    one batch. So every block that replayed its batches still does, and
    no block records a larger graph in its forward pass than before.
    """
    batch, wide = max(1, _BATCH // n), max(1, _WIDE // n)
    return wide if device.type == "cpu" and batch < _ROWS and total > wide else batch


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


def _resolution(low, high, span):
    """Truncate after 32 decay lengths beyond the horizontal growth bound."""
    stop = (32 + K * span) / (K * low)
    return stop, ceil(20 + 6 * sqrt(high / low) + (1.5 + 0.6 * K * span) * stop)


def _grid(low, high, span, device, extra=0):
    """Rays of the contour rule: every node with its azimuth samples."""
    stop, count = _resolution(low, high, span)
    count += extra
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


def _shapes(direction, length):
    """Merge intervals of bitwise equal direction and length.

    Only the carrier depends on the position. Equal values may still have
    different derivatives, so every interval stays separate under AD.
    Return the shapes and the index of each interval, or None if unmerged.
    """
    rows = torch.column_stack((direction, length))
    if rows.requires_grad or torch.autograd.forward_ad.unpack_dual(rows).tangent is not None:
        return direction, length, None
    rows, index = torch.unique(rows, dim=0, return_inverse=True)
    if 2 * len(rows) > len(index):
        return direction, length, None
    return rows[:, :3], rows[:, 3], index


def _field(center, direction, length, index, mu, v, x, y):
    def horizontal(a):
        return x * a[:, 0] + y * a[:, 1]

    carrier = (-1j * K * (v * horizontal(center) + mu * center[:, 2])).exp()[..., None]
    h = K * length / 2
    cosine = horizontal(direction)
    phase = h * (v * cosine + mu * direction[:, 2])
    moment = length[:, None] * _moment(phase, h)
    te = x * direction[:, 1] - y * direction[:, 0]
    tm = mu * cosine - v * direction[:, 2]
    fields = moment * te[..., None], moment * tm[..., None]
    if index is not None:
        fields = (a[:, index] for a in fields)
    return tuple((carrier * a).flatten(1) for a in fields)


def _block(nodes, eps, index, tiles, center, direction, length):
    """Sum one batch of rays. The index expands merged shapes to the centers."""
    mu, v, x, y, weight = (a[:, None] for a in nodes)
    soil = (eps - 1 + mu.square()).sqrt()
    rs = (mu - soil) / (mu + soil)
    rp = (eps * mu - soil) / (eps * mu + soil)
    e, p = _field(center, direction, length, index, mu, v, x, y)
    # Opposite azimuth interchanges testing and excitation. The TE unit
    # vector reverses. The downward TM vector equals the opposite upward one.
    s, t = _field(center, direction, length, index, mu, v, -x, -y)
    s, t = -weight * rs * s, weight * rp * t
    if tiles is None:
        return e.mT @ s + p.mT @ t
    return torch.cat([(e[:, a].mT @ s[:, b] + p[:, a].mT @ t[:, b]).flatten() for a, b in tiles])


def _tiles(n, pairs):
    """Cover the requested pairs and their transposes with index strips.

    Each strip of receiver rows takes one contiguous range of source
    columns. Return row and column slices of the one-sided product, or
    None when the strips cover at least 4/5 of the square.
    """
    size = max(_TILE, ceil(n / 12))
    if pairs is None or n <= size:
        return None
    count = ceil(n / size)
    row = torch.cat((pairs[0], pairs[1])) // size
    col = torch.cat((pairs[1], pairs[0]))
    start = col.new_full((count,), n).scatter_reduce_(0, row, col, "amin")
    stop = col.new_zeros(count).scatter_reduce_(0, row, col + 1, "amax")
    # Scalars, since index tensors inside a function transform have no list form.
    bounds = torch.stack((start, stop)).cpu()
    tiles, area = [], 0
    for k in range(count):
        low, high = bounds[0, k].item(), bounds[1, k].item()
        if low < high:
            rows = slice(3 * k * size, 3 * min((k + 1) * size, n))
            tiles.append((rows, slice(3 * low, 3 * high)))
            area += (rows.stop - rows.start) * 3 * (high - low)
    return None if 5 * area >= 4 * (3 * n) ** 2 else tiles


def _square(g, indices, eps, limits, extra, pairs=None, *, active=None):
    """Reaction among the indexed intervals, complete at least on the local index pairs.

    If the reverse-mode hint marks none of them, their geometry is constant.
    The soil keeps its graph, and the rule, origin, and tiles do not change.
    """
    center, direction, length = g.center[indices], g.direction[indices], g.length[indices]
    if active is not None and not active[indices].any():
        center, direction, length = center.detach(), direction.detach(), length.detach()
    origin = center.detach().mean(0) * center.new_tensor([1, 1, 0])
    # Map the shapes once for both azimuth signs and all batches. Shapes that
    # carry derivatives stay separate, so a replay sees every interval.
    direction, length, index = _shapes(direction, length)
    arguments = center - origin, direction, length
    nodes = _grid(*limits, center.device, extra)
    n = len(center)
    tiles = _tiles(n, pairs)
    batch = _rays(n, len(nodes[0]), center.device)
    reverse = (
        torch.is_grad_enabled()
        and any(a.requires_grad for a in arguments)
        and not any(torch.autograd.forward_ad.unpack_dual(a).tangent is not None for a in arguments)
    )
    matrix = 0
    for rays in zip(*(a.split(batch) for a in nodes)):
        evaluate = partial(_block, rays, eps, index, tiles)
        if reverse and len(nodes[0]) > batch:
            value = evaluate(*(a.detach() for a in arguments))
            matrix = matrix + replay(evaluate, value, *arguments)
        else:
            matrix = matrix + evaluate(*arguments)
    if tiles is not None:
        parts = matrix.split([(a.stop - a.start) * (b.stop - b.start) for a, b in tiles])
        matrix = matrix.new_zeros((3 * n, 3 * n))
        for (a, b), part in zip(tiles, parts):
            matrix[a, b] = part.view(a.stop - a.start, -1)
    return matrix + matrix.mT


def _load(i, j, low, high, span, rows):
    """Bound the rays of one block and count its distinct intervals.

    Each node has at most 11 + 0.75 K span |radial| azimuth samples, where
    |radial| <= t + 1 and the symmetric nodes t have the mean stop / 2.
    """
    width = span[rows].max().item()
    stop, count = _resolution(low[rows].min().item(), high[rows].max().item(), width)
    rays = count * (11 + 0.75 * K * width * (stop / 2 + 1))
    return rays, torch.stack((i[rows], j[rows])).unique().numel()


def _work(i, j, low, high, span, rows):
    """Bound the field evaluations of one block: rays times distinct intervals."""
    rays, m = _load(i, j, low, high, span, rows)
    return rays * m


def _cost(i, j, low, high, span, rows):
    """Estimate the arithmetic of one block in interval pairs per ray.

    One field evaluation is weighed as 160 pair products. The products
    cover the square, or roughly 2.6 strip entries per requested pair plus
    32 per interval. These are estimates of the strips of _tiles.
    """
    rays, m = _load(i, j, low, high, span, rows)
    return rays * (160 * m + min(m * m, 2.6 * len(rows) + 32 * m))


def _split(cost, span, rows, depth=_DEPTH):
    """Divide a large block at a span threshold while the estimate falls by 1/10.

    The compact part gets a shorter contour with fewer azimuth samples.
    The wide part keeps its rule and loses pairs, often intervals. Every
    part still takes the limits of its own pairs, as any other block.
    """
    if depth == 0 or len(rows) <= _LARGE:
        return [rows]
    width = span[rows]
    near, far = width.min(), width.max()
    best, parts = 0.9 * cost(rows), None
    for share in _CUTS:
        inside = width <= near + share * (far - near)
        halves = rows[inside], rows[~inside]
        if min(map(len, halves)) >= _SMALL:
            total = sum(map(cost, halves))
            if total <= best:
                best, parts = total, halves
    if parts is None:
        return [rows]
    return [part for half in parts for part in _split(cost, span, half, depth - 1)]


def _groups(center, i, j, low, high, span):
    """Keep horizontal exponential growth and the height range bounded per block.

    A block takes the lowest clearance and the widest span of its pairs, so
    one low, compact pair lengthens the contour of every wide pair. Divide
    a block once at its geometric mean clearance if the two rules need at
    most 3/4 of the estimated field evaluations. Each rule still bounds
    every pair it serves, and neither part has more rays or intervals than
    the block. On the CPU, large blocks are then divided by span. The
    blocks depend on the geometry and the device alone, never on the
    derivative mode.
    """
    middle = (center[i, :2] + center[j, :2]) / 2
    delta = middle - middle.amin(dim=0)
    levels = torch.log2(low / low.min()) / 2
    key = torch.column_stack((delta / 2, levels)).floor().long()
    _, group, counts = torch.unique(key, dim=0, return_inverse=True, return_counts=True)
    work = partial(_work, i, j, low, high, span)
    final = []
    for rows in group.argsort().split([size.item() for size in counts]):
        below = low[rows] < (low[rows].min() * low[rows].max()).sqrt()
        parts = rows[below], rows[~below]
        if below.any() and not below.all() and 4 * sum(map(work, parts)) <= 3 * work(rows):
            final.extend(parts)
        else:
            final.append(rows)
    if center.device.type == "cpu":
        cost = partial(_cost, i, j, low, high, span)
        final = [part for rows in final for part in _split(cost, span, rows)]
    return tuple(final)


def matrix(g, eps, weight, *, extra=0, active_intervals=None):
    """Evaluate only the requested reciprocal blocks. Freeze the rule, never the integrand.

    active_intervals is the solver's reverse-mode hint: one boolean per
    interval, false where the geometry is certainly constant. A block
    without any marked interval holds its geometry constant. The solver
    gives no hint under forward mode or a function transform.
    """
    n = len(g.length)
    square = partial(_square, g, eps=eps, extra=extra, active=active_intervals)
    i, j = torch.where(weight.triu() > 0)
    if len(i) == 0:
        return g.center.new_zeros((3 * n, 3 * n), dtype=torch.complex128)
    low, high, span = (a.detach()[i, j] for a in _limits(g))
    groups = _groups(g.center.detach(), i, j, low, high, span)
    if len(groups) == 1 and len(i) == n * (n + 1) // 2:
        limits = low.min().item(), high.max().item(), span.max().item()
        return square(slice(None), limits=limits)

    blocks, order = [], []
    for rows in groups:
        limits = low[rows].min().item(), high[rows].max().item(), span[rows].max().item()
        ids, local = torch.unique(torch.stack((i[rows], j[rows])), return_inverse=True)
        m = len(ids)
        value = square(ids, limits=limits, pairs=local).view(m, 3, m, 3)
        blocks.append(value[local[0], :, local[1], :])
        order.append(rows)
    order = torch.cat(order)
    i, j = i[order], j[order]
    values = torch.cat(blocks)
    result = values.new_zeros((n, 3, n, 3))
    result[i, :, j, :] = values
    result[j, :, i, :] = values.mT
    return result.reshape(3 * n, 3 * n)
