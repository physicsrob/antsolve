"""Where does the power imbalance on the passive wires enter the doublet solve?"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
from math import ceil
from multiprocessing import get_context

import torch

from experiments.galerkin import flux, meshes, sinusoidal
from necneo import Galerkin

from .controls import solve, write

HALVES = (0.08, 0.15, 0.30, 0.50, 0.70, 1.0, 1.5)
LAYOUTS = ("uniform", "upper", "reverse", "both")
SPACINGS = (0.05, 0.10)
FACTORS = (1, 2, 4, 8)


def _grade(wire, layout):
    """Arms start at the upper bends. Feeders end there."""
    if wire.tag == 5:
        yield wire
        return
    arm = wire.tag in (1, 2)
    near_start = arm == (layout != "reverse")
    previous = wire.a
    for i in range(1, wire.n + 1):
        t = i / wire.n
        if layout == "both" and not arm:
            f = 2 * t**2 if t <= 0.5 else 1 - 2 * (1 - t) ** 2
        else:
            f = t**2 if near_start else 1 - (1 - t) ** 2
        end = (
            wire.b
            if i == wire.n
            else tuple(a + f * (b - a) for a, b in zip(wire.a, wire.b, strict=True))
        )
        yield replace(wire, a=previous, b=end, n=1)
        previous = end


def fixture(spacing, factor, layout):
    if layout not in LAYOUTS:
        raise ValueError(layout)
    sample = meshes.feeder(factor, spacing=spacing)
    if layout == "uniform":
        return sample
    wires = tuple(piece for wire in sample.model.wires for piece in _grade(wire, layout))
    return replace(sample, move=layout, model=replace(sample.model, wires=wires))


def _clip(g, upper, half):
    """Local arclength intervals in wavelengths inside one axis-aligned cube."""
    u = g.direction
    if not torch.all(u.abs().sum(-1) == 1):
        raise ValueError("this diagnostic requires axis-aligned wires")
    center = g.center.new_tensor([0, 0, 15 if upper else 1])
    d = g.center * g.wavelength - center
    along = (d * u).sum(-1)
    inside = (d - u * along[:, None]).abs().amax(-1) < half
    radius = 0.5 * g.length * g.wavelength
    lo = torch.maximum(-radius, -half - along)
    hi = torch.minimum(radius, half - along)
    # Exclude round-off slivers when a face falls on a cut.
    row = torch.where(inside & (hi - lo > 1e-12))[0]
    return row, lo[row, None] / g.wavelength, hi[row, None] / g.wavelength


def _nodes(lo, hi, radius, order):
    """Resolve the change on the scale of a wire radius at either end."""
    x, w = sinusoidal._rule(order, lo.device)
    span = torch.asinh((hi - lo) / (2 * radius))
    panels = ceil(span.max().item() / 1.8)
    v = x + 1 + 2 * torch.arange(panels, device=lo.device)[:, None]
    v = span * v.flatten() / (2 * panels)
    offset = radius * torch.sinh(v)
    q = span / (2 * panels) * radius * torch.cosh(v) * w.repeat(panels)
    return torch.cat((lo + offset, hi - offset), 1), torch.cat((q, q), 1)


def line_work(g, abc, upper, half, order):
    """Return -1/2 Re integral of I* E in µW per clipped wire segment.

    The source currents retain their full support. Only the receiver integral
    is clipped. The point-field control returns -wavelength times E_axial.
    """
    row, lo, hi = _clip(g, upper, half)
    result = torch.zeros_like(g.length)
    if not len(row):
        return result
    s, weights = _nodes(lo, hi, g.radius[row, None], order)
    a, b, c = abc
    j = torch.stack((a + c, b, c), 1)
    phase = sinusoidal.K * s
    test = (
        j[row, 0:1] + j[row, 1:2] * torch.sin(phase) - 2 * j[row, 2:3] * torch.sin(phase / 2) ** 2
    )
    tile = max(1, 32768 // (len(g.length) * s.shape[1]))
    for i in range(0, len(row), tile):
        batch = slice(i, i + tile)
        response = sinusoidal._response(g, row[batch], s[batch], order)
        field = response.flatten(2) @ j.flatten()
        work = (test[batch].conj() * field).real * weights[batch]
        result[row[batch]] = 0.5e6 * work.sum(1)
    return result


def _solve(case):
    spacing, factor, layout = case
    g, abc, read = solve(Galerkin(), fixture(*case))
    accepted = 1e6 * read["accepted_w"]
    data = dict(
        spacing_m=spacing,
        segments=len(g.length),
        layout=layout,
        r_ohm=read["r_ohm"],
        x_ohm=read["x_ohm"],
        accepted_uW=accepted,
        global_uW=1e6 * read["radiated_w"] - accepted,
    )
    return g, abc, data


def scan(case):
    _, factor, _ = case
    g, abc, data = _solve(case)
    rows = []
    for order in (12, 20):
        total = line_work(g, abc, True, 15, order).sum().item()
        for upper, half in product((True, False), HALVES):
            work = line_work(g, abc, upper, half, order)
            arms, feeder, bridge = torch.split(work, (10 * factor, 14 * factor, 1))
            residual = work.sum().item() - (0 if upper else data["accepted_uW"])
            rows.append(
                dict(
                    **data,
                    order=order,
                    whole_error_uW=total - data["accepted_uW"],
                    end="upper" if upper else "drive",
                    half_m=half,
                    arms_uW=arms.sum().item(),
                    feeder_uW=feeder.sum().item(),
                    bridge_uW=bridge.item(),
                    residual_uW=residual,
                )
            )
    return rows


def boxes(case):
    spacing, factor, _ = case
    g, abc, data = _solve(case)
    # Apertures belong to the physical conductors even at an exact mesh cut.
    metal = meshes.feeder(1, spacing=spacing).model
    sites = (
        [(True, h) for h in flux.HALVES] if factor == 1 else product((True, False), (0.17, 0.47))
    )
    rows = []
    for upper, half in sites:
        for surface, field in ((16, 12), (24, 18)):
            grid = flux.box(metal, upper, half, surface)
            outward = flux.outward(g, [abc], grid, field)[0]
            work = line_work(g, abc, upper, half, surface).sum().item()
            expected = 0 if upper else data["accepted_uW"]
            rows.append(
                dict(
                    **data,
                    end="upper" if upper else "drive",
                    half_m=half,
                    surface_order=surface,
                    field_order=field,
                    line_uW=work - expected,
                    exterior_uW=outward - expected,
                    difference_uW=outward - work,
                )
            )
    return rows


def rows(exterior, jobs):
    if exterior:
        cases = [(0.05, 1, "uniform"), *product(SPACINGS, (4,), ("uniform", "upper", "both"))]
        fn = boxes
    else:
        cases = list(product(SPACINGS, reversed(FACTORS), LAYOUTS))
        fn = scan
    if jobs == 1:
        for case in cases:
            yield from fn(case)
    else:
        with ProcessPoolExecutor(min(jobs, len(cases)), mp_context=get_context("spawn")) as pool:
            for result in pool.map(fn, cases):
                yield from result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--boxes", action="store_true", help="integrate exterior E and H independently"
    )
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    args = parser.parse_args()
    write(rows(args.boxes, args.jobs))
