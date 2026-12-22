"""Closed PEC box checks at fixed physical coordinates from protocol.md."""

import csv
from functools import cache
from itertools import product
import sys

import numpy as np

from antsolve.kernels import Plan, fields

from ..local_power import pierced, plain
from .evaluate import far
from .fixtures import NAMES, cases, groups
from .subdivision import refined

# Centers and half side lengths, metres. Every crossing is perpendicular.
SOURCE = {
    "half": ((0.0, 0.0, 0.0), 0.03),
    "bend": ((0.0, 0.0, 0.0), 0.04),
    "parallel_lines": ((0.0, 0.0, 0.005), 0.03),
    "doublet": ((0.0, 0.0, 1.0), 0.5),
    "yagi": ((0.2, 0.0, 0.0), 0.03),
}
JUNCTION = ((0.0, 0.0, 15.0), 0.5)


def _face(bounds, cuts, order):
    if not cuts:
        yield from plain(bounds, order)
    elif len(cuts) == 1:
        point, radius = cuts[0]
        yield from pierced(bounds, point, radius, order)
    else:
        # Two circular holes on one face. Separate them at their midplane.
        (p, r), (q, s) = cuts
        (j,) = np.flatnonzero(np.subtract(q, p))
        mid = (p[j] + q[j]) * 0.5
        for center, radius in ((p, r), (q, s)):
            rect = list(bounds)
            rect[j] = (bounds[j][0], mid) if center[j] < mid else (mid, bounds[j][1])
            yield from pierced(tuple(rect), center, radius, order)


@cache
def samples(name, junction, order, *, half_side=None):
    """Use the original wires for the holes, including after an axial split."""
    if junction and name != "doublet":
        raise ValueError("the junction box is only defined on the doublet")
    center, w = JUNCTION if junction else SOURCE[name]
    model = cases()[name]
    if half_side is not None:
        if name != "half":
            raise ValueError("variable box size is only defined on the straight dipole")
        tip = model.wires[0].b[2]
        if not tip / model.n < half_side < tip:
            raise ValueError("the box must enclose the drive and cut both arms")
        w = half_side
    edges = tuple((v - w, v + w) for v in center)
    locations, vectors = [], []
    for axis, sign in product(range(3), (-1, 1)):
        value = center[axis] + sign * w
        bounds = edges[:axis] + edges[axis + 1 :]
        cuts = []
        for wire in model.wires:
            a, b = sorted((wire.a[axis], wire.b[axis]))
            if a < value < b:
                p = wire.a[:axis] + wire.a[axis + 1 :]
                if p != wire.b[:axis] + wire.b[axis + 1 :]:
                    raise ValueError("expected axial crossings")
                if all(lo < x < hi for x, (lo, hi) in zip(p, bounds)):
                    cuts.append((p, wire.radius))
        for coords, weights in _face(bounds, cuts, order):
            locations.append(np.insert(coords, axis, value, axis=1))
            vectors.append(weights[:, None] * (sign * np.eye(3)[axis]))
    return np.vstack(locations), np.vstack(vectors)


def outward(plan, g, abc, grid):
    points, area = grid
    result = 0.0
    for start in range(0, len(points), 256):
        s = slice(start, start + 256)
        e, h = fields(g, abc, points[s], plan=plan)
        result += np.sum(0.5 * np.cross(e, h.conj()).real * area[s])
    return result


def balances(name, group, orders=(8, 16)):
    plan = Plan(refined(name, selected=() if group == 0 else (group,)))
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    (i,) = plan.feeds
    pin = 0.5 * (plan.voltage[i] * (abc[0][i] + abc[2][i]).conj()).real.item()
    _, radiated = far(plan, g, abc, 24)
    for order in orders:
        flow = outward(plan, g, abc, samples(name, False, order))
        row = [name, group, order, pin, radiated, flow, flow - pin, radiated - flow]
        if name == "doublet":
            row.append(outward(plan, g, abc, samples(name, True, order)))
        yield row


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        (
            "case group order accepted_W far_W source_box_W source_minus_input_W "
            "far_minus_source_W junction_W"
        ).split()
    )
    for name in NAMES:
        for group in range(len(groups(name)) + 1):
            for row in balances(name, group):
                if not np.isfinite(row[3:]).all():
                    raise ValueError((name, group))
                writer.writerow(
                    [*row[:3], *(f"{x:.12g}" for x in row[3:]), *([""] * (9 - len(row)))]
                )
        print(f"Finished {name}", file=sys.stderr)


if __name__ == "__main__":
    main()
