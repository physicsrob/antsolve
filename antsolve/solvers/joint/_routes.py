"""Round tubes for the round chains of a design mesh.

Each chain of collinear legs becomes one open straight tube whose panels
follow the mesh cuts, so every panel corresponds to one mesh segment.
"""

from dataclasses import dataclass
from itertools import accumulate, pairwise
import math

import numpy as np

from . import round as _round
from ._subdivide import subdivide_tube
from .round import RoundTube

# Largest distance of a joint from the chain axis, relative to the chain
# length and to the tube radius. The smaller bound applies.
_STRAIGHT = 1e-9
_OFFSET = 1e-3
_RADIUS = 1e-12


@dataclass(frozen=True, eq=False)
class Tube:
    """One round chain, its tested drive and its mesh segments.

    drive is the tested rise of one volt from minus to plus, or None on a
    passive chain. segments holds one signed one-based mesh segment number
    per panel, negative where the path runs against the mesh segment.
    """

    surface: RoundTube
    drive: np.ndarray | None
    segments: tuple[int, ...]


def lower(layout, mesh) -> tuple[Tube, ...]:
    """Build the tubes of a mesh at the fixed dimensions of layout, in metres.

    Tubes follow the order of their first legs in the mesh. Each path runs
    along its first leg. The chain must be straight with one radius. Bent
    chains are rejected. Panel lengths come from the joint positions
    projected on the axis through the two tips.
    """
    legs = tuple(mesh._legs())
    chains = tuple(mesh._round_chains())
    for _, chain in chains:
        _round._count(sum(legs[abs(i) - 1][-1] for i in chain), "panels")

    offsets = (0, *accumulate(n for *_, n in legs))
    tubes = []
    for m, chain in chains:
        spans = []
        for i in chain:
            name, (a, b), n = legs[abs(i) - 1]
            if i < 0:
                a, b = b, a
            spans.append((name, np.array(layout.coords[a]), np.array(layout.coords[b]), n, i))

        radius = layout.radius_m[spans[0][0]]
        if any(
            not math.isclose(layout.radius_m[name], radius, rel_tol=_RADIUS, abs_tol=0.0)
            for name, *_ in spans
        ):
            raise ValueError("connected round wires and their voltage span need one radius")
        start = spans[0][1]
        axis = spans[-1][2] - start
        total = math.hypot(*axis)
        if not 0 < total < math.inf:
            raise ValueError("round wires need a positive finite length")
        axis = axis / total

        # Joint positions along the axis. The last joint defines the axis.
        at = [float((q - start) @ axis) for _, _, q, *_ in spans]
        at[-1] = total
        tolerance = min(_STRAIGHT * total, _OFFSET * radius)
        for (_, _, q, *_), s in zip(spans, at, strict=True):
            if math.hypot(*(q - start - s * axis)) > tolerance:
                raise ValueError("connected round wires must be straight and collinear")

        # Lay the parent cuts of Mesh._fractions, then split each ordinary
        # panel equally. The voltage span is already final and uniform.
        factor = mesh.round_factor
        path = _round.Path(start, axis)
        segments: list[int] = []
        factors: list[int] = []
        sign = 0
        for j, ((name, _, _, n, i), (p, q)) in enumerate(
            zip(spans, pairwise([0.0, *at]), strict=True)
        ):
            length = q - p
            if not length > 0:
                raise ValueError("round legs cannot collapse or fold back")
            head, tail = j == 0, j == len(spans) - 1
            parent = n if name is None else n // factor
            if name is None:
                path.line(length, n, drive=True)
                sign = 1 if i > 0 else -1
            elif head and tail and parent % 2 == 0:
                half = length / 2
                path.line(half, parent // 2, grading=2).line(half, parent // 2, grading=-2)
            elif head != tail:
                path.line(length, parent, grading=2 if head else -2)
            else:
                path.line(length, parent)
            factors += [n // parent] * parent
            numbers = range(offsets[abs(i) - 1] + 1, offsets[abs(i) - 1] + n + 1)
            segments += numbers if i > 0 else (-s for s in reversed(numbers))

        body = path.port(radius, m=m) if sign else path.tube(radius, m=m)
        if factor > 1:
            body = subdivide_tube(body, factors)
        if sign:
            drive = sign * _round.drive(body)
            drive.setflags(write=False)
            tubes.append(Tube(body.surface, drive, tuple(segments)))
        else:
            tubes.append(Tube(body, None, tuple(segments)))
    return tuple(tubes)
