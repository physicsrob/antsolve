"""Lower NEC wire declarations to straight spans before transforming or joining them.

The first span retains the declaration for numbering. Subsequent spans have
the same tag and one segment apiece. The report retains the input dimensions.
"""

from math import cos, isfinite, sin, sqrt

from .cards import DeckError, Unsupported
from .kernels.profile import NEC2
from .model import Wire

# HELIX uses a shorter constant than ARC or the kernel. Its truncation
# affects the end coordinates after complete turns.
_HELIX_PI = 3.1415926


def _arc(card):
    tag, n = card.ints
    radius, start, stop, wire_radius = card.reals[:4]
    angle = start * NEC2.radians_per_degree
    step = (stop - start) * NEC2.radians_per_degree / n
    a = (radius * cos(angle), 0.0, radius * sin(angle))
    for k in range(n):
        angle += step
        b = (radius * cos(angle), 0.0, radius * sin(angle))
        yield Wire(tag, 1, a, b, wire_radius, generated=k != 0)
        a = b


def _helix(card):
    tag, n = card.ints
    spacing, length, a1, b1, a2, b2, wire_radius = card.reals
    dz = abs(length / n)

    def point(z):
        # HELIX fills only B1 for cylinders and only B2 for cones.
        if a1 == a2:
            rx, ry = a1, b1 or a1
        else:
            rx = a1 + (a2 - a1) * z / abs(length)
            ry = b1 + ((b2 or a2) - b1) * z / abs(length)
        angle = 2 * _HELIX_PI * z / spacing
        x, y = rx * cos(angle), ry * sin(angle)
        return (x, y, z) if length > 0 else (y, x, z)

    z = 0.0
    a = point(z)
    for k in range(n):
        z += dz
        b = point(z)
        yield Wire(tag, 1, a, b, wire_radius, generated=k != 0)
        a = b


def _taper(card, continuation):
    tag, n = card.ints
    a, stop = card.reals[:3], card.reals[3:6]
    ratio, radius, end_radius = continuation.reals[:3]
    radius_ratio = (end_radius / radius) ** (1.0 / (n - 1))
    delta = tuple(y - x for x, y in zip(a, stop, strict=True))
    if abs(ratio - 1.0) < 1e-6:
        unit = tuple(x / n for x in delta)
        step = ratio = 1.0
    else:
        length = sqrt(sum(x * x for x in delta))
        unit = tuple(x / length for x in delta)
        step = length * (1 - ratio) / (1 - ratio**n)
    for k in range(n):
        # WIRE always substitutes the submitted last endpoint.
        b = stop if k == n - 1 else tuple(x + d * step for x, d in zip(a, unit, strict=True))
        yield Wire(tag, 1, a, b, radius, generated=k != 0)
        step *= ratio
        radius *= radius_ratio
        a = b


def expand_wire(card, remaining, continuation=None):
    """Validate one complete GW, GW with GC, GA or GH before creating spans."""
    tag, n = card.ints
    f = card.reals
    if tag < 0 or n <= 0:
        raise DeckError(card, "bad wire tag or segment count")
    if n > remaining:
        raise Unsupported(card, "segment count exceeds implementation limits")
    if card.code == "GW":
        if f[:3] == f[3:6] or f[6] < 0:
            raise DeckError(card, "bad wire")
        if f[6]:
            return [Wire(tag, n, f[:3], f[3:6], f[6])]
        if n < 2:
            raise DeckError(card, "taper requires at least two segments")
        if continuation is None:
            raise DeckError(card, "zero-radius GW requires GC")
        if any(continuation.ints + continuation.reals[3:]):
            raise Unsupported(continuation, "extra GC fields")
        if min(continuation.reals[:3]) <= 0:
            raise DeckError(continuation, "GC needs positive length ratio and radii")
        spans = _taper(card, continuation)
    elif card.code == "GA":
        radius, start, stop, wire_radius = f[:4]
        if any(f[4:]):
            raise Unsupported(card, "extra GA fields")
        if min(radius, wire_radius) <= 0 or not 0 < abs(stop - start) < 360.00001:
            raise DeckError(card, "invalid arc radius or angle")
        if n <= 2 and abs(stop - start) >= 360:
            raise DeckError(card, "closed arc needs at least three segments")
        spans = _arc(card)
    elif card.code == "GH":
        spacing, length, a1, b1, a2, b2, wire_radius = f
        if not spacing or not length or min(a1, a2, wire_radius) <= 0 or min(b1, b2) < 0:
            raise DeckError(card, "invalid helix spacing, length or radii")
        spans = _helix(card)
    else:
        raise ValueError("expected a wire declaration")
    try:
        wires = list(spans)
    except (ArithmeticError, ValueError) as exc:
        raise DeckError(continuation or card, "wire expansion out of range") from exc
    for w in wires:
        if w.a == w.b or w.radius <= 0 or not all(map(isfinite, (*w.a, *w.b, w.radius))):
            raise DeckError(continuation or card, "degenerate wire segment")
    return wires
