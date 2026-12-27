"""Evaluate analytical wire edges across the Galerkin solver's wire paths."""

from functools import partial
from math import pi

import torch

from ...kernels import NEC2, Geometry
from .. import sinusoidal
from ..sinusoidal import K
from . import _earth_cpu, cylinder, soil, spectrum
from ._cpu import worker_count
from .differentiation import reaction, replay
from .edges import edges
from .pairs import _translate, integrate, reactions
from .source import SCALE, charge_potential, element
from .windows import Pair, clipped, pairs


def _apply_cutoff(p, base, cutoff, rule, order):
    lo, hi = clipped(p, cutoff)
    inside = (lo == -p.S) & (hi == p.S)
    outside = hi == lo
    crossing = ~inside & ~outside
    result = base.clone()
    if outside.any():
        result[outside] = element(p.select(outside), order)
    if crossing.any():
        # Only the receiver is cut. Keep the source center and moment fixed.
        q = p.select(crossing)
        low, high = lo[crossing], hi[crossing]

        def section(r, start, stop):
            m, h = (start + stop) / 2, (stop - start) / 2
            return _translate(K * m), r._replace(delta=r.delta + m[:, None] * r.u, S=h)

        tr, sub = section(q, low, high)
        local = SCALE * rule(K * sub.delta, sub.u, sub.v, K * sub.S, K * sub.T, K * sub.a)
        combined = tr @ local
        for start, stop in ((-q.S, low), (high, q.S)):
            i = (stop > start).nonzero().flatten()
            if len(i):
                tr, sub = section(q.select(i), start[i], stop[i])
                combined = combined.index_add(0, i, tr @ element(sub, order))
        result[crossing] = combined
    return result


def _matrix(n, chunks):
    return torch.cat(chunks).view(n, n, 3, 3).transpose(1, 2).reshape(3 * n, 3 * n)


def _local(plan, g, rule, order, *, image=False):
    n = plan.n
    base = reactions(g, rule, image=image)
    if plan.kh is None:
        return base, base
    square = base.view(n, 3, n, 3).transpose(1, 2).reshape(n * n, 3, 3)
    blocks = []
    for ids in torch.arange(n * n, device=g.center.device).split(1024):
        pair = pairs(g, ids, image=image)
        blocks.append(_apply_cutoff(pair, square[ids], plan.kh, rule, order))
    return base, _matrix(n, blocks)


# Smallest jobs worth the compiled CPU loops of the fixed soil: live pairs of
# a reverse-mode pass, and distinct detached pairs of any forward. A cold
# process breaks even near 30-40k live or 130-150k distinct pairs, where the
# compilation costs about 14 s with the first derivative and 8 s without.
# Twice that amortizes it with margin.
_GRAD_PAIRS = 65536
_VALUE_PAIRS = 262144


def _compiled(plan, image, paired):
    """True where the compiled loops may replace the paired rule on fixed soil."""
    field = plan.sommerfeld
    if not paired or plan.kh is not None or image.j.device.type != "cpu":
        return False
    if field.epsc.real < 1 and field.epsc.imag == 0:
        return False
    table = field.table
    dual = torch.autograd.forward_ad.unpack_dual
    return table is None or not any(
        q.requires_grad or dual(q).tangent is not None for q in table.regions
    )


def _soil_values(evaluate, image, *, share, batch=512, bulk=None):
    """Blocks of all rows. bulk takes the distinct rows of a large job, or returns None."""
    ids = torch.arange(len(image.j), device=image.j.device)
    if share:
        # Identical translated pairs see the same soil.
        ids, restore = image.distinct_images()
    blocks = bulk(ids) if bulk is not None and len(ids) >= _VALUE_PAIRS else None
    if blocks is None:
        blocks = torch.cat([evaluate(image.select(chunk)) for chunk in ids.split(batch)])
    return blocks[restore] if share else blocks


def _soil_tiles(evaluate, image, live=None, bulk=None):
    """Share values only. Translated pairs can still move independently.

    Rows outside the optional live mask keep their value as a constant.
    bulk is the hook of _soil_values for the detached distinct rows.
    """
    frozen = Pair(*(x.detach() for x in image))
    values = _soil_values(evaluate, frozen, share=True, bulk=bulk)
    rows = None if live is None or live.all() else live.nonzero().flatten()
    if rows is not None and not len(rows):
        return values
    # Gather the live rows once, then split every tensor once. Each split is
    # a single graph node, so backward concatenates the tile adjoints instead
    # of adding one full-length buffer per tile.
    kept, part = (values, image) if rows is None else (values[rows], image.select(rows))

    def tile(value, *coordinates, j):
        def recompute(*coordinates):
            return evaluate(Pair(*coordinates, j))

        return replay(recompute, value, *coordinates)

    chunks = zip(*(x.split(128) for x in (kept, *part)), strict=True)
    tiles = torch.cat([tile(*chunk[:-1], j=chunk[-1]) for chunk in chunks])
    # Restore the original row order around the constant rows.
    return tiles if rows is None else values.index_copy(0, rows, tiles)


def _ground(plan, g, order, subset=None, *, paired=True, active_intervals=None):
    n = plan.n
    ids = torch.arange(n * n, device=g.center.device) if subset is None else subset
    if plan.sommerfeld is None:
        return _matrix(
            n,
            [
                soil.reflection(plan, g, pairs(g, chunk, image=True), order)
                for chunk in ids.split(512)
            ],
        )
    image = pairs(g, ids, image=True)
    evaluate = partial(soil.sommerfeld, plan, order=order, paired=paired)
    active = any(x.requires_grad for x in image[:-1])
    forward = any(torch.autograd.forward_ad.unpack_dual(x).tangent is not None for x in image[:-1])
    # The nested quadratures can retain gigabytes of field samples. For
    # large reverse-mode jobs, recompute one block at a time in backward.
    table = plan.sommerfeld.table
    fixed = table is None or not any(q.requires_grad for q in table.regions)

    # Large CPU jobs on fixed soil take compiled loops. None from them means
    # unsupported inputs, which keep the tensor rules.
    def values(rows):
        # Detached rows record no graph, whatever the caller differentiates.
        part = Pair(*(x.detach() for x in image.select(rows)))
        return _earth_cpu.blocks(plan, part, order, paired, ids[rows], workers=worker_count())

    bulk = values if not forward and _compiled(plan, image, paired) else None
    if active and torch.is_grad_enabled() and not forward:
        live, blocks = None, None
        if active_intervals is not None:
            # A pair is fixed only when neither of its intervals can move.
            live = active_intervals[ids // n] | active_intervals[ids % n]
        if bulk is not None and (len(ids) if live is None else int(live.sum())) >= _GRAD_PAIRS:
            blocks = _earth_cpu.blocks(
                plan, image, order, paired, ids, active_intervals, workers=worker_count()
            )
            bulk = None  # Asked once. A decline also holds for the detached rows.
        if blocks is None and len(ids) > 512 and fixed:
            # Few live pairs can still leave many distinct fixed ones. Those
            # take the compiled forward, and only the live rows replay.
            blocks = _soil_tiles(evaluate, image, live, bulk)
        elif blocks is None:
            blocks = _soil_values(evaluate, image, share=False)
    else:
        # Without a graph, translated copies share one evaluation first.
        share = n >= 8 and not active and not forward
        blocks = _soil_values(evaluate, image, share=share, bulk=bulk)
    if subset is not None:
        blocks = blocks.new_zeros((n * n, 3, 3)).index_copy(0, ids, blocks)
    return _matrix(n, [blocks])


def _earth(plan, g, rule, order, spectral, *, active_intervals=None):
    if plan.sommerfeld is None:
        return _ground(plan, g, order)
    # Keep explicit KH and the table-only research control on their
    # original single-ray equation.
    paired = spectral and plan.kh is None
    weight = spectrum.fraction(g) if paired else None
    subset = None
    if weight is not None and (weight > 0).any():
        integral = spectrum.matrix(
            g, plan.sommerfeld.epsc, weight, active_intervals=active_intervals
        )
        subset = torch.where(weight.flatten() < 1)[0]
        if not len(subset):
            return integral
    _, reflected = _local(plan, g, rule, order, image=True)
    table = _ground(plan, g, order, subset, paired=paired, active_intervals=active_intervals)
    table = table - plan.sommerfeld.frati * reflected
    if subset is None:
        return table
    w = weight.repeat_interleave(3, dim=0).repeat_interleave(3, dim=1)
    return table + w * (integral - table)


def fields(plan, g, order=12, *, spectral=True, active_intervals=None):
    """Raw line fields. Set spectral=False only to isolate the older soil quadrature."""
    if plan.sommerfeld is not None:
        plan.sommerfeld.check_wavelength(g.wavelength)
    fast = partial(integrate, near=partial(edges, order=order))
    # Curvature through parallelism needs the full angular dependence.
    graded = partial(edges, analytic=False, order=max(order, 16))
    complete = partial(integrate, near=graded, endpoints=False)
    rule = partial(reaction, fast, complete)
    base, actual = _local(plan, g, rule, order)
    extra = None
    if plan.ground == 1:
        mirror, reflected = _local(plan, g, rule, order, image=True)
        base, actual = base - mirror, actual - reflected
    elif plan.ground in (0, 2):
        extra = _earth(plan, g, rule, order, spectral, active_intervals=active_intervals)
    if plan.kh is not None:
        delta = actual - base
        extra = delta if extra is None else extra + delta
    return base, extra


# Quadrature samples per charge-potential batch. The larger one serves CPU
# jobs that fill it at least once.
_TRACE_SAMPLES = 32768
_TRACE_SAMPLES_CPU = 393216


def _joint_traces(plan, g):
    """Return incident ends and common radii when a joint correction may be needed.

    Use the current basis connections. A reflected or patch endpoint has a
    self-link, and crossing wires need not be electrically connected.
    """
    # At a uniform radius the joint correction vanishes, but its derivative
    # can be nonzero if the radii can vary independently.
    fixed = (
        not g.radius.requires_grad
        and torch.autograd.forward_ad.unpack_dual(g.radius).tangent is None
    )
    if len(plan.m.wires) == 1 or (fixed and torch.all(g.radius == g.radius[0])):
        return plan.idx[:0], plan.idx[:0], g.radius[:0]
    own = g.radius.repeat_interleave(2)
    change, count = torch.zeros_like(own), torch.zeros_like(own)
    for j, side, _ in plan.conn:
        connected = (j != plan.idx) & (plan.wid[j] != plan.wid)
        end = (2 * plan.idx + (side == 1))[connected]
        diff = g.radius[j[connected]] - own[end]
        change = change.index_add(0, end, diff)
        count = count.index_add(0, end, torch.ones_like(diff))
    # If both potentials use exactly the same fixed radius, their
    # difference vanishes for every column and every displacement.
    ends = torch.where(change != 0 if fixed else count > 0)[0]
    radius = own[ends] + change[ends] / (count[ends] + 1)
    return ends // 2, ends % 2, radius


def _moving_ends(plan, active):
    """Mark the interval ends whose position or common radius can move.

    The common radius of a fixed interval follows every interval joined to it.
    """
    moving = active.repeat_interleave(2)
    for j, side, _ in plan.conn:
        # Each end appears once per connection group. A self-link adds nothing.
        moving[2 * plan.idx + (side == 1)] |= active[j]
    return moving


def _reciprocal(plan, g, h, order, active=None):
    """Make the reduced kernel reciprocal after canceling interior traces.

    Integration by parts of the receiver derivative gives one signed end
    current times the source charge potential. With different radii that
    potential depends on the side from which the joint is approached. Use
    a common value so Kirchhoff's sum cancels before averaging the two
    radius kernels. Retain the physical open-end charges.

    active is the solver's reverse-mode interval mask. The potential of a
    fixed source at a fixed end is then a constant and keeps no graph.
    """
    i, end, common = _joint_traces(plan, g)
    if len(i):
        side = g.center.new_tensor([-1.0, 1.0])
        offset = g.length[:, None] * side / 2
        phase = K * offset
        trace = side[:, None] * torch.stack(
            (torch.ones_like(phase), phase.sin(), -2 * (phase / 2).sin().square()), -1
        )
        q = g.center[i] + offset[i, end, None] * g.direction[i]
        mirror = q.new_tensor([1.0, 1.0, -1.0])

        def difference(rows, columns):
            """Own minus shared potential at some ends, from all or selected sources."""
            source, charge = g, trace
            if columns is not None:
                parts = (x[columns] for x in (g.center, g.direction, g.length, g.radius))
                source, charge = Geometry(*parts, g.wavelength), trace[columns]

            def at(point):
                own = charge_potential(source, point, g.radius[i[rows]], charge, order)
                shared = charge_potential(source, point, common[rows], charge, order)
                return own - shared

            value = at(q[rows])
            if plan.ground == 1:
                value = value - at(q[rows] * mirror)
            return value

        large = i.device.type == "cpu" and len(i) * plan.n * order >= _TRACE_SAMPLES_CPU
        samples = _TRACE_SAMPLES_CPU if large else _TRACE_SAMPLES

        def contrast(rows, columns=None):
            width = plan.n if columns is None else len(columns)
            tile = max(1, samples // (width * order))
            return torch.cat([difference(part, columns) for part in rows.split(tile)])

        rows = torch.arange(len(i), device=i.device)
        live = None if active is None else _moving_ends(plan, active)[2 * i + end]
        if live is None or live.all() or not active.any():
            value = contrast(rows)
        else:
            # Only the moving sources of a fixed end need a graph.
            still, fixed, free = rows[~live], torch.where(~active)[0], torch.where(active)[0]
            with torch.no_grad():
                constant = contrast(still, fixed)
            block = torch.cat((constant, contrast(still, free)), 1)
            value = block.new_zeros((len(i), plan.n, 3))
            value = value.index_put((still[:, None], torch.cat((fixed, free))), block)
            if live.any():
                value = value.index_copy(0, rows[live], contrast(rows[live]))
        scale = 1j * NEC2.eta / (4 * pi * K)
        correction = -scale * trace[i, end, :, None] * value.flatten(1)[:, None, :]
        h = h.view(plan.n, 3, -1).index_add(0, i, correction).reshape_as(h)
    # Reciprocity is complex symmetric, without conjugation.
    return (h + h.mT) / 2


def project(plan, g, trial, h, extra, order, *, active_intervals=None):
    """Test the three local source currents before restricting the trial space."""
    # Without a mask every source keeps its graph.
    options = {} if active_intervals is None else {"active": active_intervals}
    h = _reciprocal(plan, g, h, order, **options)
    if extra is not None:
        h = h + extra
    return sinusoidal.restrict(plan, trial, h), sinusoidal.means(g, trial)


def wire_map(plan, g, trial, order=12, *, active_intervals=None):
    """Return the tested wire reactions and the mean-current map."""
    # EK selects the higher-order transverse correction to the cylinder.
    h, extra = fields(plan, g, order, active_intervals=active_intervals)
    # With the mask, fixed pairs of the local corrections keep no graph.
    local = active_intervals
    h = cylinder.correct(h, g, order=order, extended=plan.ek, active_intervals=local)
    if plan.ground != -1:
        soil_image = plan if plan.ground in (0, 2) else None
        h = cylinder.correct(
            h,
            g,
            image=True,
            soil=soil_image,
            order=order,
            extended=plan.ek,
            active_intervals=local,
        )
    if extra is not None and plan.kh is None:
        # Both ray directions approximate the same reciprocal ground
        # reaction. Use their mean, as in the direct wire block. Preserve
        # the one-sided current-element approximation on explicit KH.
        extra = (extra + extra.mT) / 2
    return project(plan, g, trial, h, extra, order, active_intervals=local)
