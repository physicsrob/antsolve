"""Real Green reactions of cut jackets, including exposed metal and air layers.

Keep one full-length sheet per distinct radius. The trace is zero on
bare panels, but their metal charge sees the dielectric on every sleeve.
Each cut face also sees both directions along the metal, even at a bend.
"""

from dataclasses import replace

import numpy as np

from . import _cap_pair, _cap_self, _cap_side, _polarization, _shell
from ._coverage import panel_rows, periodic, subpath
from .types import _tensor


def components(tube, layer):
    """Mirror the local sheet ordering in every mutual interaction."""
    parts = [(tube, _tensor(tube.a, "metal radius", real=True), False)]
    inner = layer.inner_radius
    if inner != tube.a:
        parts.append((tube, _tensor(inner, "inner_radius", real=True), False))
    parts.append((tube, layer.outer_radius, False))
    if not periodic(tube, layer.intervals):
        shell = replace(tube, a=inner)
        for start, stop in layer.intervals:
            parts.append((subpath(shell, start, stop), layer.outer_radius, True))
    return parts


def _sides(tube, edge):
    """March along the metal both ways from a cut, ending at the opposite ring."""
    n = tube.panels
    if not tube.closed:
        return ((0, edge, 1), (edge, n, 0))
    # Keep both adjacent panels in the singular local rule even when
    # the cut lies next to the first ring of the periodic metal.
    edge %= n
    along = np.cumsum(tube.length[panel_rows(tube, edge, edge + n, 1)])
    cut = (edge + 1 + int(np.argmin(abs(along[:-1] - along[-1] / 2)))) % n
    return ((cut, edge + n if edge < cut else edge, 1), (edge, cut + n if cut < edge else cut, 0))


def gram(tube, b, order, derivative, k, inner, intervals):
    """Return the value or total b derivative at fixed metal and inner radii."""
    shell = replace(tube, a=inner)
    radii = [tube.a, b] if inner == tube.a else [tube.a, inner, b]
    d = tube.panels * (2 * tube.m + 2)
    rim = _polarization._RIM
    edges = [] if periodic(tube, intervals) else [i for span in intervals for i in span]
    size = len(radii) * d + len(edges) * rim
    result = np.zeros((size, size))
    options = dict(order=order, derivative=derivative, k=k)
    # Each invocation resolves the singular self term and the nearly
    # coincident sheets together. Only the outer sheet moves with b.
    outer = slice((len(radii) - 1) * d, len(radii) * d)
    for i, body in enumerate((tube,) if inner == tube.a else (tube, shell)):
        pair = _shell.gram(body, b, **options)
        side = slice(i * d, (i + 1) * d)
        result[side, side] = pair[:d, :d]
        result[side, outer] = pair[:d, d:]
        result[outer, side] = pair[d:, :d]
        result[outer, outer] = pair[d:, d:]
        del pair
    if inner != tube.a and not derivative:
        result[: 2 * d, : 2 * d] = _shell.gram(tube, inner, **options)
    if not edges:
        return result

    local = dict(local=True, **options)
    zero = np.zeros(3)
    same = _cap_self.gram(inner, b, **options)
    for i, edge in enumerate(edges):
        row = len(radii) * d + i * rim
        cap = slice(row, row + rim)
        result[cap, cap] = same
        for j, earlier in enumerate(edges[:i]):
            start = len(radii) * d + j * rim
            other = slice(start, start + rim)
            between = subpath(shell, earlier, edge)
            pair = _cap_pair.gram(between, between, b, b, zero, **local)
            result[other, cap], result[cap, other] = pair, pair.T

        # March away from the exact cut in both directions. The local
        # kernel integrates the integrable edge singularity at either
        # cylinder and the narrow near field across any air layer.
        for start, stop, end in _sides(tube, edge):
            if start == stop:
                continue
            piece = subpath(shell, start, stop)
            for j, radius in enumerate(radii):
                side = j * d + panel_rows(tube, start, stop, 2 * tube.m + 2)
                link = _cap_side.gram(piece, piece, b, radius, zero, end=end, **local)
                result[cap, side], result[side, cap] = link, link.T
    return result
