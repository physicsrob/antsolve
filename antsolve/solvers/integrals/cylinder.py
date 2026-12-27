"""Local, reciprocal wire-surface correction to the reduced line potential.

The line calculation supplies propagation, radiation and the point traces.
On the continuous current and charge densities, replace the short-range
electrostatic potential by its mean over circular cross sections. Coordinates
are in radians. The double integral on a common axis uses exact overlaps.
"""

import torch

from ..sinusoidal import K, _rule, sinc_minus_one
from .edges import basis
from .source import SCALE


def _static(r2, a, b):
    """Difference of the coaxial ring and reduced potentials at separation R.

    The mean of 1 / sqrt(R² + (a-b)² + 4ab sin²(phi/2)) is the reciprocal
    arithmetic-geometric mean of its two limiting distances. Quadrature
    never samples the logarithmic singularity at R=0, a=b.
    """
    lo = (r2 + (a - b).square()).sqrt()
    hi = (r2 + (a + b).square()).sqrt()
    for _ in range(8):
        lo, hi = (lo * hi).sqrt(), (lo + hi) / 2
    line = (torch.rsqrt(r2 + a.square()) + torch.rsqrt(r2 + b.square())) / 2
    return 1 / hi - line


def _window(r2, a, b):
    """Turn off the static correction smoothly outside the local region."""
    x = ((r2.sqrt() / (a + b) - 8) / 16).clamp(0, 1)
    t = torch.where(x < 0.5, x, 1 - x)
    smooth = t**6 * (462 + t * (-1980 + t * (3465 + t * (-3080 + t * (1386 - 252 * t)))))
    return torch.where(x < 0.5, 1 - smooth, smooth)


def _off_axis(delta, u, v, a, b, extended):
    """Transverse terms through order two, or order four with EK.

    Expand the two independent ring offsets about R² + a² + b². The axial
    mean already contains all powers of the coaxial chord. Subtract those
    contributions at each retained order.
    """
    r2 = delta.square().sum(-1)
    m = delta - u * (u * delta).sum(-1, keepdim=True)
    n = delta - v * (v * delta).sum(-1, keepdim=True)
    x, y = a.square() * m.square().sum(-1), b.square() * n.square().sum(-1)
    d = 1 / (r2 + a.square() + b.square())
    second = 0.75 * (x + y)
    if extended:
        ab = (a * b).square()
        cosine = (u * v).sum(-1)
        second = second + (3 / 8) * ab * (cosine.square() - 1) - (15 / 4) * ab * (m * n).sum(-1) * d
        second = second + (105 / 64) * (x * x + y * y + 4 * x * y) * d * d
    return _window(r2, a, b) * (_static(r2, a, b) + second * d.square() * d.sqrt())


def _mean(phase, half):
    # sin and cos - 1 averaged over a short overlap. Evaluating sinc - 1
    # directly loses the constant term of an electrically short element.
    c = sinc_minus_one(half)
    return (1 + c) * phase.sin(), c - 2 * (1 + c) * (phase / 2).sin().square()


def _overlap(s, t, length):
    """Means of f_i(s) f_j(t) - f'_i(s) f'_j(t) at fixed s-t."""
    si, ci = _mean(s, length / 2)
    sj, cj = _mean(t, length / 2)
    sn, cn = _mean(s + t, length)
    return torch.stack(
        (torch.ones_like(s), sj, cj, si, -(cn + 1), sn - si, ci, sn - sj, cn - ci - cj), -1
    )


def _panels(near, size, scale, order, singular):
    """Nodes on [0,1] graded toward the closest axial separation.

    Only the fractional nodes are frozen. Moving geometry changes the
    integration limits and all physical displacements.
    """
    near = near.detach().clamp(0, 1)
    delta = size.new_tensor([0.0, 1.0]) - near[:, None]
    row, side = torch.where(delta != 0)
    step = delta[row, side]
    ratio = step.abs() * size.detach()[row] / scale.detach()[row]
    count = 1 + torch.log2(ratio.clamp_min(1)).ceil().long()
    panel = torch.arange(len(row), device=row.device).repeat_interleave(count)
    index = torch.arange(len(panel), device=row.device)
    exponent = index + 1 - count.cumsum(0)[panel]
    first = exponent == 1 - count[panel]
    hi = torch.exp2(exponent.to(size.dtype))
    lo = torch.where(first, 0, hi / 2)
    row = row[panel]
    x, w = _rule(order, size.device)
    x, w = (1 + x) / 2, w / 2
    graded = first & singular[row]
    t = torch.where(graded[:, None], x**6, x)
    weight = torch.where(graded[:, None], 6 * x**5 * w, w)
    dt = step[panel, None] * (lo[:, None] + (hi - lo)[:, None] * t)
    weights = step[panel].abs() * (hi - lo)
    return row, dt, weights[:, None] * weight


def _shape(short, long, x, y, part, t):
    """Length and midpoints of the line s-t=constant inside two intervals."""
    length = short * torch.where(part == 0, t, torch.where(part == 2, 1 - t, 1.0))
    offset = (t - 0.5) * (long - short)
    p = torch.where(part == 1, torch.where(x > y, offset, 0.0), (part - 1) * (x - length) / 2)
    q = torch.where(part == 1, torch.where(y > x, -offset, 0.0), (1 - part) * (y - length) / 2)
    return length, p, q


def _skew(center, u, v, a, b, length, p, q, order, extended):
    """Integrate the remaining coordinate along the overlap for skew pairs."""
    with torch.no_grad():
        direction = length.detach()[:, None] * (u.detach() - v.detach())
        span = direction.norm(dim=-1)
        dot = (center.detach() * direction).sum(-1)
        near = (0.5 - dot / span.square().clamp_min(torch.finfo(span.dtype).tiny)).clamp(0, 1)
        rmin = (center.detach() + (near - 0.5)[:, None] * direction).norm(dim=-1)
        # Keep the overlap integral on a single panel when nearly parallel.
        # Close skew axes require a separate set of panels at each axial node.
        keep = (rmin < 24 * (a + b)).nonzero().flatten()
        split = (span > rmin) & (span > 0)
        near = torch.where(split, near, 0.0)
        scale = torch.maximum(rmin, (a + b) / 16)
        graded = rmin < (a + b) / 16
        row, dx, weighted = _panels(near[keep], span[keep], scale[keep], order, graded[keep])
        idx = keep[row]
        x = near[idx, None] - 0.5 + dx
    value = center.new_zeros((len(center), 9))
    for block in torch.arange(len(idx), device=idx.device).split(32768 // order):
        i = idx[block]
        h = length[i, None] * x[block]
        r = center[i, None, :] + h[..., None] * (u[i] - v[i])[:, None, :]
        potential = _off_axis(r, u[i, None, :], v[i, None, :], a[i, None], b[i, None], extended)
        s, t = p[i, None] + h, q[i, None] + h
        f, g = basis(s), basis(t)
        z = torch.zeros_like(s)
        df = torch.stack((z, s.cos(), -s.sin()), -1)
        dg = torch.stack((z, t.cos(), -t.sin()), -1)
        weight = (weighted[block] * potential)[..., None]
        cosine = (u[i] * v[i]).sum(-1)
        mean = (f.mT @ (weight * g)) * cosine[:, None, None] - df.mT @ (weight * dg)
        value = value.index_add(0, i, mean.flatten(1))
    return value


def _pairs(delta, u, v, x, y, a, b, order, extended):
    """Convolve the two intervals in the difference of their axial coordinates."""
    cosine = (u * v).sum(-1)
    sign = torch.where(cosine >= 0, 1.0, -1.0)
    # A corner contact is a singularity. Choose the orientation for which
    # the overlap vanishes there, including at a right angle.
    us, vt = x[:, None] * u / 2, y[:, None] * v / 2
    limit = 1e-10 * (x + y)

    def touching(offset):
        return ((delta + offset).detach().norm(dim=-1) < limit) | (
            (delta - offset).detach().norm(dim=-1) < limit
        )

    sign = torch.where(touching(us - vt) & (cosine < 0.95), -1.0, sign)
    sign = torch.where(touching(us + vt) & (cosine > -0.95), 1.0, sign)
    v = v * sign[:, None]
    short, long = torch.minimum(x, y), torch.maximum(x, y)
    sizes = torch.stack((short, long - short, short), 1)
    pair, piece = torch.where(sizes > 0)
    width = sizes[pair, piece]
    axis = (u + v) / 2
    z = (delta * axis).sum(-1) / axis.square().sum(-1)
    mid = z[pair] + (piece - 1) * long[pair] / 2
    near = (0.5 - mid.detach() / width.detach()).clamp(0, 1)
    near = torch.where((near - near.round()).abs() < 1e-10, near.round(), near)
    closest = mid + (near - 0.5) * width
    # Preserve the distance to a common endpoint even when the two
    # centers carry different rounding errors from a large translation.
    precision = torch.finfo(x.dtype).eps
    joined = closest.detach().abs() < 2048 * precision * (x[pair] + y[pair] + z[pair].abs())
    closest = torch.where(joined, closest - closest.detach(), closest)
    cross = delta - z[:, None] * axis
    same = ((u - v).detach().abs().amax(-1) < 1e-12) & (
        cross.detach().norm(dim=-1) < 1e-10 * (a + b)
    )
    scale = torch.maximum(closest.abs(), (a[pair] + b[pair]) / 16)
    row, step, w = _panels(
        near, width, scale, order, closest.detach().abs() < (a[pair] + b[pair]) / 16
    )
    i = pair[row]
    k = piece[row, None]
    coord = near[row, None] + step
    length, p, q = _shape(short[i, None], long[i, None], x[i, None], y[i, None], k, coord)
    axial = closest[row, None] + width[row, None] * step
    values = length.new_zeros((*length.shape, 9))
    collinear = same[i]
    if collinear.any():
        r2 = axial[collinear].square()
        aa, bb = a[i[collinear], None], b[i[collinear], None]
        weight = _static(r2, aa, bb) * _window(r2, aa, bb)
        values[collinear] = weight[..., None] * _overlap(
            p[collinear], q[collinear], length[collinear]
        )
    if (~collinear).any():
        choose = (~collinear).nonzero().flatten()
        for batch in choose.split(max(1, 16384 // (order * order))):
            idx = i[batch].repeat_interleave(order)
            s, t = p[batch].flatten(), q[batch].flatten()
            center = (
                cross[idx]
                + axial[batch].reshape(-1, 1) * axis[idx]
                + ((s + t) / 2)[:, None] * (u[idx] - v[idx])
            )
            part = _skew(
                center,
                u[idx],
                v[idx],
                a[idx],
                b[idx],
                length[batch].flatten(),
                s,
                t,
                order,
                extended,
            )
            values[batch] = part.reshape(len(batch), order, 9)
    total = (w * width[row, None] * length)[..., None] * values
    matrix = values.new_zeros((len(x), 9)).index_add(0, i, total.sum(1)).reshape(-1, 3, 3)
    parity = torch.stack((sign, torch.ones_like(sign), sign), 1)
    return matrix * parity[:, None, :]


def _smooth(delta, u, v, x, y, a, b, order, extended):
    """Integrate the static correction on a well separated rectangle."""
    nodes, w = _rule(order, delta.device)
    s, t = x[:, None] * nodes / 2, y[:, None] * nodes / 2
    r = (
        delta[:, None, None, :]
        + s[:, :, None, None] * u[:, None, None, :]
        - t[:, None, :, None] * v[:, None, None, :]
    )
    potential = _off_axis(
        r, u[:, None, None, :], v[:, None, None, :], a[:, None, None], b[:, None, None], extended
    )

    def terms(q):
        derivative = torch.stack((torch.zeros_like(q), q.cos(), -q.sin()), -1)
        return basis(q), derivative

    f, df = terms(s)
    g, dg = terms(t)
    weights = potential * (w[:, None] * w)
    dot = (u * v).sum(-1)[:, None, None]
    return (x * y / 4)[:, None, None] * (dot * (f.mT @ weights @ g) - df.mT @ weights @ dg)


def _rules(distance, x, y, radius, order):
    """Guard both separation and phase. Leave singular and long pairs graded.

    The two boundaries of the radial taper are only C5. Near either one,
    use a short rectangle and the highest order, or keep the graded rule.
    The window width is sixteen times the sum of the two radii.
    """
    hi, lo = torch.maximum(x, y) / 2, torch.minimum(x, y) / 2
    span = hi + lo
    boundary = ((distance - 8 * radius).abs() <= span) | ((distance - 24 * radius).abs() <= span)
    remaining = torch.ones_like(hi, dtype=torch.bool)
    if order == 12:
        for n, ratio, phase in (
            (4, 0.025, 0.05),
            (6, 0.09, 0.22),
            (9, 0.19, 0.33),
            (12, 0.33, 0.48),
        ):
            mask = (hi <= (distance - lo) * ratio) & (hi <= phase)
            mask &= ~boundary | ((n == 12) & (span < 0.5 * radius))
            yield _smooth, n, torch.where(remaining & mask)[0]
            remaining &= ~mask
    yield _pairs, order, torch.where(remaining)[0]


def correction(g, i, j, *, image=False, soil=None, order=12, extended=False, active_intervals=None):
    """Upper-triangular pairs inside the static window, with their corrections.

    active_intervals is the solver's reverse-mode hint: one boolean per
    interval, False only where the center, direction, length and radius
    cannot depend on a differentiable input. A pair of two fixed intervals
    is integrated without a graph. The soil factor always keeps its graph.
    With the hint, moving pairs precede fixed ones within each rule.
    """
    center, tangent = g.center, g.direction
    if image:
        flip = center.new_tensor([1.0, 1.0, -1.0])
        center, tangent = center * flip, tangent * flip
    d = g.center[i] - center[j]
    radius = g.radius
    limit = (g.length[i] + g.length[j]) / 2 + 24 * (radius[i] + radius[j])
    keep = d.detach().square().sum(-1) <= limit.detach().square()
    i, j = i[keep], j[keep]
    if not len(i):
        return i, j, None
    blocks, indices = [], []
    sizes = K * g.length.detach()
    radii = K * radius.detach()
    rules = _rules(
        K * d.detach()[keep].norm(dim=-1), sizes[i], sizes[j], radii[i] + radii[j], order
    )
    enabled = torch.is_grad_enabled()
    for integrate, n, rows in rules:
        parts = ((rows, enabled),)
        if active_intervals is not None and enabled:
            # A pair is fixed only when neither of its intervals can move.
            moving = active_intervals[i[rows]] | active_intervals[j[rows]]
            parts = ((rows[moving], True), (rows[~moving], False))
        batch = 512 if integrate is _pairs else 65536 // (n * n)
        for part, graph in parts:
            if not len(part):
                continue
            indices.append(part)
            for group in part.split(batch):
                left, right = i[group], j[group]
                with torch.set_grad_enabled(graph):
                    blocks.append(
                        integrate(
                            K * (g.center[left] - center[right]),
                            g.direction[left],
                            tangent[right],
                            K * g.length[left],
                            K * g.length[right],
                            K * radius[left],
                            K * radius[right],
                            n,
                            extended,
                        )
                    )
    delta = (-SCALE if image else SCALE) * torch.cat(blocks)
    order_idx = torch.cat(indices)
    i, j = i[order_idx], j[order_idx]
    if soil is not None:
        # The local correction is electrostatic. Use the TM image at the
        # center ray in GN 0, or the static image coefficient in GN 2.
        if soil.sommerfeld is not None:
            delta = delta * soil.sommerfeld.frati
        else:
            displacement = g.center[i] - center[j]
            distance = (
                displacement.square().sum(-1) + (radius[i].square() + radius[j].square()) / 2
            ).sqrt()
            _, tm, _ = soil.image_factors(g, displacement[None], distance[None], sources=j)
            delta = delta * tm[0, :, None, None]
    return i, j, delta


def correct(matrix, g, *, image=False, soil=None, order=12, extended=False, active_intervals=None):
    """Add the reactive correction to the symmetric wire block."""
    n = len(g.length)
    i, j = torch.triu_indices(n, n, device=g.center.device)
    i, j, delta = correction(
        g,
        i,
        j,
        image=image,
        soil=soil,
        order=order,
        extended=extended,
        active_intervals=active_intervals,
    )
    if delta is None:
        return matrix
    out = matrix.view(n, 3, n, 3).transpose(1, 2).clone()
    out[i, j] += delta
    other = i != j
    out[j[other], i[other]] += delta[other].mT
    return out.transpose(1, 2).reshape_as(matrix)
