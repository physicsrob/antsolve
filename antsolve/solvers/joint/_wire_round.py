"""Mutual reaction between thin-wire samples and a round tube.

Distances are metres in global coordinates and k is the free-space wave
number in radians per metre. The wire is a filament on its axis carrying
the local shapes A, B, C of each segment along that segment's tangent.
The tube is tested with the panel moments of round.triplets: left and
right values of I, the hoop moment aH and the mean bubble, each weighted
by the surface metric used in round_fields.

The result is the tested electric field of unit local wire shapes,
j k ETA / (4 pi) times the difference of the vector and charge
reactions, where both charges are divergences divided by k.
"""

from math import pi
from numbers import Integral

import numpy as np
import torch

from torch.utils.checkpoint import checkpoint

from . import round, round_fields
from .types import ETA

_SCRATCH_BYTES = 128 * 2**20
# Real offsets, distance and the complex kernel with one temporary each.
_PAIR_BYTES = 96

# Close pairs. An axial Gauss cell may be at most _REACH times its gap to
# the tube surface, and at most _REACH radians long. The periodic rule asks
# exp(-_DECAY) of its first aliased harmonic, which decays as
# (1 + gap / a) ** -(angles - m - 1) for a parallel filament.
_REACH = 1.5
_DECAY = 20.0
_LEVELS = 40
# One refined tile holds at most _TILE_BYTES of kernel pairs, counted at
# _KERNEL_BYTES each for offsets, distance, kernel and their temporaries.
_TILE_BYTES = 32 * 2**20
_KERNEL_BYTES = 256
# Most kernel evaluations spent on the refined pairs of one wire and tube,
# the same with and without gradients. This is a safeguard on work. It stops
# a plan whose run time would be unreasonable before any kernel is evaluated.
# It is not a bound on the memory of a whole solve. Tiles of _TILE_BYTES hold
# the kernel pairs whatever this count, and the memory of a solve also
# depends on its matrices and on any autograd graph.
_MAX_KERNELS = 500_000_000


def _gap(a, b, c, d):
    """Minimum distance between the closed segments ab and cd of each row.

    This is physical._distance for rows of points. A segment of no length
    counts as its point.
    """

    def to_segment(p, q, v):
        vv = (v * v).sum(1)
        t = np.clip(((p - q) * v).sum(1) / np.where(vv > 0, vv, 1.0), 0.0, 1.0)
        return np.linalg.norm((p - q) - t[:, None] * v, axis=1)

    u, v, w = b - a, d - c, c - a
    normal = np.cross(u, v)
    denom = (normal * normal).sum(1)
    safe = np.where(denom > 0, denom, 1.0)
    # The shortest common perpendicular can fall inside both segments.
    t = (np.cross(w, v) * normal).sum(1) / safe
    s = (np.cross(w, u) * normal).sum(1) / safe
    inside = (denom > 0) & (t >= 0) & (t <= 1) & (s >= 0) & (s <= 1)
    perpendicular = np.abs((w * normal).sum(1)) / np.sqrt(safe)
    ends = np.minimum(
        np.minimum(to_segment(a, c, v), to_segment(b, c, v)),
        np.minimum(to_segment(c, a, u), to_segment(d, a, u)),
    )
    return np.where(inside, perpendicular, ends)


def _rounded(count):
    """Round angle counts up to four steps per octave so that leaves share rules."""
    step = 2.0 ** np.maximum(np.floor(np.log2(count)) - 2, 0)
    return np.ceil(count / step) * step


def _plan(tube, start, end, k, count, work):
    """Find the close panel and interval pairs and cut them into Gauss cells.

    start and end (n, 3) are the fixed ends of the wire intervals, count is
    the number of angles of the ordinary rule and work the kernel
    evaluations of one cell per angle. A pair is close when a whole panel
    or interval exceeds _REACH gaps or _REACH radians, or the ordinary
    angles do not resolve the gap. A far pair of an electrically long panel
    or interval is therefore refined too, and its interval needs the Gauss
    samples that _genuine checks. The longer cell of a close pair is halved
    until every cell is within _REACH gaps and _REACH radians. The plan
    fails when its cells need more than _MAX_KERNELS kernel evaluations.

    Returns the (panels, n) mask of close pairs and one row per cell with
    panel, its fractions u0 and u1, interval, its fractions v0 and v1, and
    the number of angles.
    """
    n = len(start)
    span = np.linalg.norm(end - start, axis=1)
    bend = np.linalg.norm(tube.curvature, axis=1)
    far = tube.frame(np.arange(tube.panels), 1.0)[0]
    # Allow for the rounding of translated coordinates, as the contact check does.
    slack = 4 * np.spacing(max(np.abs(x).max(initial=0.0) for x in (start, end, tube.origin, far)))
    panel, interval = (x.reshape(-1).astype(float) for x in np.indices((tube.panels, n)))
    low, high = np.zeros(panel.size), np.ones(panel.size)
    cells = np.stack((panel, low, high, interval, low, high), axis=1)
    close = np.zeros((tube.panels, n), dtype=bool)
    leaves, total = [], 0.0
    for level in range(_LEVELS):
        i, j = cells[:, 0].astype(np.int64), cells[:, 3].astype(np.int64)
        u0, u1, v0, v1 = cells[:, 1], cells[:, 2], cells[:, 4], cells[:, 5]
        h, run = tube.length[i] * (u1 - u0), span[j] * (v1 - v0)
        along = end[j] - start[j]
        with np.errstate(divide="ignore", invalid="ignore"):
            chord = _gap(
                tube.frame(i, u0)[0],
                tube.frame(i, u1)[0],
                start[j] + v0[:, None] * along,
                start[j] + v1[:, None] * along,
            )
            # An arc stays within its sagitta of the chord.
            sagitta = bend[i] * h * h / 8
            gap = chord - tube.a - sagitta - slack
            need = tube.m + 1 + np.ceil(_DECAY / np.log1p(gap / tube.a))
        size = np.maximum(h, run)
        bad = ~(gap > 0)
        split = bad | (size > _REACH * gap) | (k * size > _REACH)
        touching = bad & ~(sagitta > slack)
        if touching.any():
            at = np.flatnonzero(touching)[0]
            raise ValueError(
                f"wire interval {j[at]} touches round panel {i[at]} or is not finite"
            )
        if level == 0:
            near = split | (need > count)
            close[i[near], j[near]] = True
            cells, i, j, h, run, gap, need = (x[near] for x in (cells, i, j, h, run, gap, need))
            size, bad, split = size[near], bad[near], split[near]
        done = ~split
        angles = _rounded(np.maximum(count, need[done]))
        total += work * angles.sum()
        # Every unfinished cell costs at least two cells of the ordinary rule.
        least = total + 2.0 * work * count * split.sum()
        if not least <= _MAX_KERNELS:
            at = np.argmin(np.where(np.isfinite(gap), gap, -np.inf))
            raise ValueError(
                f"the close or electrically long pairs of this wire and round tube need "
                f"at least {least:.3g} kernel evaluations, above the limit of "
                f"{_MAX_KERNELS}, and the smallest remaining gap is "
                f"{max(gap[at], 0.0):.3g} m between wire interval {j[at]} and "
                f"round panel {i[at]}"
            )
        leaves.append(np.column_stack((cells[done], angles)))
        if not split.any():
            break
        # Halve the longer cell. An unresolved arc halves the panel cell.
        part = cells[split]
        column = np.where((run > h)[split] & ~bad[split], 4, 1)
        rows = np.arange(len(part))
        middle = (part[rows, column] + part[rows, column + 1]) / 2
        first, second = part.copy(), part.copy()
        first[rows, column + 1] = middle
        second[rows, column] = middle
        cells = np.concatenate((first, second))
    else:
        raise ValueError("unresolved gap between a wire interval and a round panel")
    return close, np.concatenate(leaves)


def _intervals(samples):
    """Live center (n, 3) and length (n,) of the sampled intervals in metres.

    Gauss nodes are symmetric about the center and the weights of the
    constant shape add up to the length.
    """
    return samples.points.mean(1), samples.current[:, :, 0].sum(1)


def _genuine(samples, center, length, k, used):
    """Require Gauss samples of the shapes 1, sin(ks), cos(ks) - 1 on straight intervals."""
    q = samples.points.shape[1]
    x, w = np.polynomial.legendre.leggauss(q)
    center, length, tangent, points, current, charge = (
        y.detach().cpu().numpy()[used]
        for y in (center, length, samples.tangent, samples.points, samples.current, samples.charge)
    )
    s = 0.5 * length[:, None] * x
    phase = k * s
    zero = np.zeros_like(s)
    shapes = (0.5 * length[:, None] * w)[..., None] * np.stack(
        (zero + 1, np.sin(phase), np.cos(phase) - 1, zero, np.cos(phase), -np.sin(phase)), -1
    )
    given = np.concatenate((current, charge), axis=2)
    straight = center[:, None] + s[..., None] * tangent[:, None]
    limit = 1e-6 * length[:, None, None]
    if not ((np.abs(given - shapes) <= limit).all() and (np.abs(points - straight) <= limit).all()):
        raise ValueError(
            "a wire this close to a round tube needs the Gauss samples of _wire.samples"
        )


def _tile(tube, k, x, w, leaf, phi, count, center, tangent, length):
    """Moments of some Gauss cells over some angles of their periodic rule.

    leaf rows are those of _plan with one common number of angles, count.
    x and w are Gauss nodes and weights on the unit interval for both axes,
    phi the angles of this tile. center, tangent and length are the live
    intervals. Returns complex (cells, 4p + 2, 3) for p = 2m + 1 with the
    vector rows of round.triplets followed by minus its charge rows.
    """
    device = center.device

    def fixed(a, dtype=torch.float64):
        return torch.as_tensor(np.ascontiguousarray(a), device=device).to(dtype)

    order, p = len(x), 2 * int(tube.m) + 1
    i, j = leaf[:, 0].astype(np.int64), leaf[:, 3].astype(np.int64)
    cut = leaf[:, 2] - leaf[:, 1]
    u = leaf[:, 1, None] + cut[:, None] * x
    cs, sn = np.cos(phi), np.sin(phi)
    basis = np.ones((len(phi), p))
    angles = phi[:, None] * np.arange(1, tube.m + 1)
    basis[:, 1::2], basis[:, 2::2] = np.cos(angles), np.sin(angles)
    basis = fixed(basis / count, torch.complex128)
    origin, t, e, f = tube.frame(i[:, None], u)
    e, f = e[:, :, None, :], f[:, :, None, :]
    ring = origin[:, :, None, :] + tube.a * (cs[:, None] * e + sn[:, None] * f)
    hoop = fixed(cs[:, None] * f - sn[:, None] * e)
    metric = fixed(1 - tube.a * (tube.curvature[i] @ np.stack((cs, sn))), torch.complex128)
    weight = fixed((tube.length[i] * cut)[:, None] * w)
    left, right, bubble, slope = (
        fixed(y, torch.complex128) for y in (1 - u, u, 4 * u * (1 - u), 1 - 2 * u)
    )

    # The local shapes use the arc length from the center of the whole interval.
    index = torch.as_tensor(j, device=device)
    span, direction = length[index], tangent[index]
    v0, width = fixed(leaf[:, 4]), fixed(leaf[:, 5] - leaf[:, 4])
    s = span[:, None] * (v0[:, None] + width[:, None] * fixed(x) - 0.5)
    gauss = (span * width)[:, None] * fixed(w)
    points = center[index][:, None] + s[..., None] * direction[:, None]
    phase = k * s
    zero = torch.zeros_like(phase)
    shapes = torch.stack(
        (zero + 1, phase.sin(), -2 * (phase / 2).sin().square(), zero, phase.cos(), -phase.sin()),
        -1,
    )
    source = (gauss[..., None] * shapes).to(torch.complex128)

    target = fixed(ring.reshape(len(leaf), -1, 1, 3))
    distance = (target - points[:, None]).square().sum(-1).sqrt()
    field = torch.polar(1 / distance, -k * distance) @ source
    field = field.reshape(len(leaf), order, len(phi), 6)
    potential, scalar = field[..., :3], field[..., 3:]

    along = (torch.einsum("bod,bd->bo", fixed(t), direction) * weight).to(torch.complex128)
    around = (torch.einsum("boad,bd->boa", hoop, direction) * weight[:, :, None]).to(
        torch.complex128
    )
    modes = metric[:, :, None] * basis
    axial = torch.einsum("boac,baj->bojc", potential, modes) * along[:, :, None, None]
    turns = torch.einsum("boac,aj->bjc", potential * around[..., None], basis)
    density = torch.einsum("boac,aj->bojc", scalar, basis) * weight[:, :, None, None]
    return torch.cat(
        (
            torch.einsum("bojc,bo->bjc", axial, left),
            torch.einsum("bojc,bo->bjc", axial, right),
            turns,
            torch.einsum("boc,bo->bc", axial[:, :, 0], bubble)[:, None],
            -density.sum(1),
            -torch.einsum("boc,bo->bc", density[:, :, 0], slope)[:, None],
        ),
        dim=1,
    )


def _refined(tube, k, order, leaves, n, center, tangent, length):
    """Sum the cells of every close pair in bounded tiles.

    Returns the moments (pairs, 4p + 2, 3) of _tile with the panel and the
    interval of each pair. Tiles are recomputed during a backward pass, so
    the graph never holds more than one tile of kernels.
    """
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (1 + x) / 2, w / 2
    keys, pair = np.unique(
        leaves[:, 0].astype(np.int64) * n + leaves[:, 3].astype(np.int64), return_inverse=True
    )
    pair = pair.reshape(-1)
    live = torch.is_grad_enabled() and any(y.requires_grad for y in (center, tangent, length))
    out = torch.zeros(
        (len(keys), 4 * (2 * int(tube.m) + 1) + 2, 3), dtype=torch.complex128, device=center.device
    )
    room = max(1, _TILE_BYTES // (_KERNEL_BYTES * order * order))
    for count in np.unique(leaves[:, 6]):
        rows = np.flatnonzero(leaves[:, 6] == count)
        count = int(count)
        phi = (2 * pi / count) * np.arange(count)
        width = min(count, room)
        batch = max(1, room // width)
        for a in range(0, len(rows), batch):
            part = rows[a : a + batch]
            index = torch.as_tensor(pair[part], device=center.device)
            for b in range(0, count, width):
                args = (tube, k, x, w, leaves[part], phi[b : b + width], count)
                if live:
                    local = checkpoint(_tile, *args, center, tangent, length, use_reentrant=False)
                else:
                    local = _tile(*args, center, tangent, length)
                out = out.index_add(0, index, local)
    return out, keys // n, keys % n


def _scatter(out, lift, local, panel, wire, stride):
    """Add the transposed lift of moments (pairs, stride, 3) of single pairs."""
    sorted_rows, row, col, weight = lift
    low, high = np.searchsorted(sorted_rows, (panel * stride, (panel + 1) * stride))
    size = high - low
    pair = np.repeat(np.arange(len(panel)), size)
    entry = np.arange(size.sum()) - np.repeat(np.cumsum(size) - size, size) + np.repeat(low, size)

    def index(a):
        return torch.as_tensor(a.astype(np.int64), device=out.device)

    entry = index(entry)
    inner = row[entry] - index(panel[pair] * stride)
    values = local[index(pair), inner] * weight[entry, None]
    columns = index(3 * wire[pair])[:, None] + torch.arange(3, device=out.device)
    return out.index_put((col[entry][:, None], columns), values, accumulate=True)


def _azimuth(tube, k, azimuth):
    """Number of equally spaced angles for the periodic rule on each ring."""
    least = round_fields._angles(tube.m, k * tube.a)
    if azimuth is None:
        return max(20 + 4 * tube.m, least)
    if isinstance(azimuth, bool) or not isinstance(azimuth, Integral) or azimuth < 2 * tube.m + 3:
        raise ValueError("azimuth must be an integer exceeding twice the angular order by 3")
    return int(azimuth)


def _transposed(triples, device):
    """Sort a sparse lift by local row so each panel group owns one slice."""
    row, col, weight = triples
    order = np.argsort(row, kind="stable")
    index = (torch.as_tensor(x[order].astype(np.int64), device=device) for x in (row, col))
    return row[order], *index, torch.as_tensor(weight[order], device=device)


def _accumulate(out, lift, local, start, stride):
    """Add the transpose of a sparse lift applied to one group of panel moments."""
    sorted_rows, row, col, weight = lift
    flat = local.reshape(-1, out.shape[1])
    low, high = np.searchsorted(sorted_rows, (start * stride, start * stride + len(flat)))
    values = flat.index_select(0, row[low:high] - start * stride) * weight[low:high, None]
    return out.index_add(0, col[low:high], values)


def cross(tube, samples, k, *, order=8, azimuth=None):
    """Test the field of local wire shapes on a round tube.

    samples is a trusted _wire.Samples of float64 tensors on one device
    for n wire segments and q Gauss nodes.
    points (n, q, 3) are in metres, tangent (n, 3) is the unit current
    direction, and current and charge (n, q, 3) hold the A, B, C shapes
    and their divergences / k, both already multiplied by Gauss lengths.
    order is the Gauss order along each tube panel and azimuth the number
    of angles on each ring, by default at least 20 and growing with tube.m.

    A panel and an interval that are close for these rules, as _plan
    decides, are integrated instead on Gauss cells of this order on both
    axes, with as many angles as the gap needs and at least azimuth. This
    needs straight intervals with Gauss samples of the local shapes at
    wave number k, as _wire.samples makes them. Their centers and lengths
    are read from points and from the weights of the constant shape.

    Returns complex128 (tube.n, n, 3) in ohms. The ordinary pairs are
    differentiable in all four sample tensors. The close pairs are
    differentiable in points, tangent and the weights of the constant
    shape only, and carry no derivative with respect to charge or the
    other current weights. The plan uses detached numbers, so the result
    is piecewise differentiable. The tube is fixed and must not touch the
    wire.
    """
    round._storage(tube)
    k = round._number(k, "wavenumber")
    if isinstance(order, bool) or not isinstance(order, Integral) or not 1 <= order <= 64:
        raise ValueError("order must be an integer from 1 to 64")
    count = _azimuth(tube, k, azimuth)
    points = samples.points
    n, q = points.shape[:2]
    device = points.device

    def fixed(a, dtype=torch.float64):
        return torch.as_tensor(np.ascontiguousarray(a), device=device).to(dtype)

    p = 2 * int(tube.m) + 1
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (1 + x) / 2, w / 2
    phi = (2 * pi / count) * np.arange(count)
    cs, sn = np.cos(phi), np.sin(phi)
    basis = np.ones((count, p))
    angles = phi[:, None] * np.arange(1, tube.m + 1)
    basis[:, 1::2], basis[:, 2::2] = np.cos(angles), np.sin(angles)
    basis = fixed(basis / count, torch.complex128)
    left, right, bubble, slope = (
        fixed(y, torch.complex128) for y in (1 - x, x, 4 * x * (1 - x), 1 - 2 * x)
    )

    vector, charge = (_transposed(t, device) for t in round.triplets(tube, k))
    source = torch.cat((samples.current, samples.charge), dim=2).to(torch.complex128)
    tangent = samples.tangent
    out = source.new_zeros((tube.n, 3 * n))

    # Plan with fixed numbers. Only the accepted cells see the live geometry.
    wire_center, wire_length = _intervals(samples)
    half = (0.5 * wire_length[:, None] * tangent).detach()
    ends = ((wire_center.detach() + sign * half).cpu().numpy() for sign in (-1, 1))
    close, leaves = _plan(tube, *ends, k, count, order * order)
    keep = None
    if len(leaves):
        used = np.unique(leaves[:, 3].astype(np.int64))
        _genuine(samples, wire_center, wire_length, k, used)
        keep = fixed(~close, torch.complex128)

    step = max(1, _SCRATCH_BYTES // (_PAIR_BYTES * order * count * max(1, n * q)))
    for start in range(0, tube.panels, step):
        rows = np.arange(start, min(start + step, tube.panels))
        axis, t, e, f = tube.frame(rows[:, None], x[None, :])
        e, f = e[:, :, None, :], f[:, :, None, :]
        ring = axis[:, :, None, :] + tube.a * (cs[:, None] * e + sn[:, None] * f)
        hoop = fixed(cs[:, None] * f - sn[:, None] * e)
        metric = fixed(1 - tube.a * (tube.curvature[rows] @ np.stack((cs, sn))), torch.complex128)
        weight = fixed(tube.length[rows, None] * w)

        # Contract the kernel with all six wire shapes before any tube moment.
        # Pairs are laid out (n, ring point, q), so the contraction is one
        # batched product and the graph keeps a single copy of the kernel.
        target = fixed(ring.reshape(-1, 3))
        dx, dy, dz = (target[:, i, None] - points[:, None, :, i] for i in range(3))
        distance = (dx * dx + dy * dy + dz * dz).sqrt()
        kernel = torch.polar(1 / distance, -k * distance)
        del dx, dy, dz, distance
        field = kernel @ source
        del kernel
        field = field.transpose(0, 1).reshape(len(rows), order, count, n, 6)
        if keep is not None:
            # Close pairs are integrated once, by the refined rule below.
            field = field * keep[int(rows[0]) : int(rows[-1]) + 1, None, None, :, None]
        potential, scalar = field[..., :3], field[..., 3:]

        along = (torch.einsum("pod,nd->pon", fixed(t), tangent) * weight[:, :, None]).to(
            torch.complex128
        )
        around = (torch.einsum("poad,nd->poan", hoop, tangent) * weight[:, :, None, None]).to(
            torch.complex128
        )
        modes = metric[:, :, None] * basis
        axial = torch.einsum("poanc,paj->pojnc", potential, modes) * along[:, :, None, :, None]
        turns = torch.einsum("poanc,aj->pjnc", potential * around[..., None], basis)
        density = torch.einsum("poanc,aj->pojnc", scalar, basis) * weight[:, :, None, None, None]

        moments = torch.cat(
            (
                torch.einsum("pojnc,o->pjnc", axial, left),
                torch.einsum("pojnc,o->pjnc", axial, right),
                turns,
                torch.einsum("ponc,o->pnc", axial[:, :, 0], bubble)[:, None],
            ),
            dim=1,
        )
        charges = torch.cat(
            (density.sum(1), torch.einsum("ponc,o->pnc", density[:, :, 0], slope)[:, None]),
            dim=1,
        )
        out = _accumulate(out, vector, moments, int(rows[0]), 3 * p + 1)
        out = _accumulate(out, charge, -charges, int(rows[0]), p + 1)
    if keep is not None:
        local, panel, wire = _refined(
            tube, k, order, leaves, n, wire_center, tangent, wire_length
        )
        out = _scatter(out, vector, local[:, : 3 * p + 1], panel, wire, 3 * p + 1)
        out = _scatter(out, charge, local[:, 3 * p + 1 :], panel, wire, p + 1)
    return (out * (1j * k * ETA / (4 * pi))).reshape(tube.n, n, 3)
