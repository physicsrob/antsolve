"""Two measured square loops, in SI units, with no measured responses as input."""

from dataclasses import dataclass
from math import pi


@dataclass(frozen=True)
class Loop:
    perimeter: float
    radius: float
    span: float
    jacket_radius: float | None = None


INCH = 0.0254
COATED = Loop(8 * INCH, 0.0125 * INCH, 0.002, 0.073 * INCH)
BLOCK = Loop(12.09 * INCH, 0.016 * INCH, INCH / 8)
C = 299_792_458.0


@dataclass(frozen=True)
class Mesh:
    # Panels along half of a flat, a quarter turn, and the driven interval.
    half: int = 6
    turn: int = 3
    drive: int = 2
    m: int = 1
    level: int = 3  # (2*level, level, 2*level) intervals on the box
    order: int = 10
    mutual: int = 8


def square(loop, mesh=Mesh(), *, bend=2.0, span=1.0):
    """Closed round wire in xz, driven up the right side.

    Bend radius is in units of outside radius. The two corners on each side
    add up to one quarter circle per side. Keep arclength fixed, including
    all four bends. Span is a multiplier on the nominal physical drive width.
    """
    from necneo.solvers.joint import TubePath

    radius = bend * (loop.jacket_radius or loop.radius)
    straight = loop.perimeter / 4 - pi * radius / 2
    width = span * loop.span
    path = TubePath((straight / 2 + radius, 0, -straight / 2), (0, 0, 1))
    half = (straight - width) / 2
    path.line(half, mesh.half).line(width, mesh.drive, drive=True).line(half, mesh.half)
    for tangent in ((-1, 0, 0), (0, 0, -1), (1, 0, 0)):
        path.arc(radius, tangent, mesh.turn).line(straight, 2 * mesh.half)
    path.arc(radius, (0, 0, 1), mesh.turn)
    return path.port(loop.radius, m=mesh.m, closed=True)
