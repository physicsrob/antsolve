"""Lower NEC wire declarations to straight spans before transforming or joining them.

The first span retains the declaration for numbering. Subsequent spans have
the same tag and one segment apiece. The report retains the input dimensions.
"""

from math import atan, cos, isfinite, sin, sqrt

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
    from .program import DeckError, Unsupported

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


def _helix_records(card):
    spacing, length, a1, b1, a2, b2, _ = card.reals
    if a2 != a1:
        angle = atan(a2 / (abs(length) + abs(length) * a1 / (a2 - a1)))
        yield f"     THE CONE ANGLE OF THE SPIRAL IS{angle:10.4f}"
        return
    pi = _HELIX_PI
    if not b1 or a1 == b1:
        diameter = 2 * a1
        pitch = atan(spacing / (pi * diameter))
        turn = diameter * pi / cos(pitch)
        pitch = 180 * pitch / pi
    else:
        # Match the printed HELIX expression, including multiplication by
        # the major diameter inside the square root.
        major, minor = 2 * max(a1, b1), 2 * min(a1, b1)
        diameter = sqrt((major**2 + minor**2) / 2 * major)
        turn = 2 * pi * diameter
        pitch = 180 / pi * atan(spacing / (pi * diameter))
    yield f"     THE PITCH ANGLE IS{pitch:10.4f}"
    yield f"     THE LENGTH OF WIRE/TURN IS{turn:10.4f}"


def wire_records(card, number, first):
    """DATAGN records the raw shape once, even after expansion or scaling."""
    f = card.reals
    if card.code == "GC":
        yield f"         ABOVE WIRE IS TAPERED.  SEG. LENGTH RATIO ={f[0]:9.5f}"
        yield f"                                 RADIUS FROM{f[1]:9.5f} TO{f[2]:9.5f}"
        return
    tag, count = card.ints
    row = f" {number:5d}"
    if card.code == "GA":
        row += f"  ARC RADIUS ={f[0]:9.5f}  FROM{f[1]:8.3f} TO{f[2]:8.3f} DEGREES"
        row += " " * 11 + f"{f[3]:11.5f}  "
    elif card.code == "GH":
        yield f"     HELIX STRUCTURE-   AXIAL SPACING BETWEEN TURNS ={f[0]:8.3f} TOTAL AXIAL LENGTH ={f[1]:8.3f}"
        row += "  RADIUS OF HELIX =" + "".join(f"  {v:8.3f}" for v in f[2:6])
        row += " " * 7 + f"{f[6]:11.5f}   "
    else:
        row += "".join(f"{x:11.5f}" for x in f[:3])
        row += " " + "".join(f"{x:11.5f}" for x in f[3:]) + "  "
    row += f"{count:5d}    {first:5d} {first+count-1:5d}   {tag:5d}"
    if len(row) != 114:
        raise ValueError("wire specification overflow")
    yield row
    if card.code == "GH":
        yield from _helix_records(card)
