"""Mix NEC magnetic patch tests with integrated electric tests on the wires."""

from itertools import accumulate

import torch

from ..kernels import mixed
from ..kernels.arrays import host
from ..kernels.near import dx_curl
from . import contact, sinusoidal


def contacts(sampling, connections):
    """Preserve the actual contacting end when an input interval is subdivided."""
    if not connections:
        return ()
    starts = tuple(accumulate(sampling.parts, initial=0))
    return tuple(
        (starts[number - 1] + 1 if side < 0 else starts[number], side, first)
        for number, side, first in connections
    )


def _electric(plan, g, p, trial, order):
    """Patch E tested in volts. Return the patch columns and wire-end correction."""
    s, w = sinusoidal._observation(g, order)
    tests = sinusoidal._weighted_tests(s, w, plan.profile.two_pi).to(trial.dtype)
    joined = plan.m.patch_connections
    regions = tuple(contact.regions(p, joined))
    n, m = len(g.center), len(p.center)
    blocks = []
    tile = max(1, 32768 // (m * s.shape[1]))
    for start in range(0, n, tile):
        stop = min(start + tile, n)
        rows = slice(start, stop)
        tangent = g.direction[rows, None, None, None]
        points = g.center[rows, None] + g.direction[rows, None] * s[rows, :, None]
        field = 0
        radial = []
        for sign, values in mixed._patch_fields(plan, g, p, points.flatten(0, 1), magnetic=False):
            projected = (values.reshape(stop - start, -1, m, 2, 3) * tangent).sum(-1)
            if sign == 1:
                for number, side, first in joined:
                    i, j = number - 1, first - 1
                    # Every test sees the same parent-face interpolation.
                    # Restricting it to the first child makes the effective
                    # physical extent of the contact change with subdivision.
                    projections = [
                        contact.project(plan, g, p, i, side, j, row, points[row - start])
                        for row in range(start, stop)
                    ]
                    regular, singular = zip(*projections, strict=True)
                    projected[:, :, j : j + 4] = torch.stack(regular)
                    radial.append(torch.stack(singular))
                if regions:
                    contact.extend(g, p, regions, rows, points, projected, radial, order)
            field = field + sign * projected
        columns = field.flatten(2)
        if joined:
            columns = torch.cat((columns, torch.stack(radial, -1)), dim=2)
        blocks.append(torch.bmm(tests[rows].transpose(1, 2), columns))
    integrated = trial.reshape(3 * n, n).mH @ torch.cat(blocks).flatten(0, 1)
    patch = -g.wavelength * integrated[:, : 2 * m]
    if not joined:
        return patch, 0

    # The ninth PCINT component multiplies signed I(end)/lambda.
    # Against −lambda E the wavelength cancels. A touching segment
    # may support more than one expansion column.
    ends = []
    for number, side, _ in joined:
        i = number - 1
        angle = side * plan.profile.pi * g.length[i]
        a, b, c = trial[i]
        ends.append(side * (a + angle.sin() * b - 2 * (angle / 2).sin().square() * c))
    return patch, -integrated[:, 2 * m :] @ torch.stack(ends)


def assemble(plan, g, p, trial, wires, *, order=12, tile=64):
    """Keep the magnetic patch rows and change the electric wire tests."""
    if not plan.n:
        return mixed.assemble(plan, g, (), wires, p, tile)
    electric, correction = _electric(plan, g, p, trial, order)
    # Use the actual trial currents in the magnetic patch equation.
    # The local third coefficient multiplies cos - 1. Convert the wire
    # currents in A to the normalization of the magnetic kernel.
    source = trial.flatten(0, 1) / g.wavelength
    magnetic = []
    for start in range(0, len(p.center), tile):
        rows = slice(start, start + tile)
        wire = sum(
            torch.stack((a, b, c - a), -1).flatten(1) @ source
            for a, b, c in mixed._patch_wire_fields(plan, g, p, rows)
        )
        patch = mixed._patch_patch(plan, g, p, rows)
        magnetic.append(torch.cat((wire, patch), dim=1))
    return torch.cat((torch.cat((wires + correction, electric), dim=1), *magnetic), dim=0)


def near_field(plan, g, p, currents, points, kind, via_curl):
    """Use the same magnetic convention for both source types in one response."""

    def sample(sites, magnetic=False):
        return host(mixed.near_field(plan, g, p, currents, sites, magnetic=magnetic))

    if kind == "H" and via_curl:
        return dx_curl(sample, points, g.wavelength)
    return sample(points, kind == "H")
