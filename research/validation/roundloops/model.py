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
    from antsolve.solvers.joint import TubePath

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


@dataclass(frozen=True)
class Setting:
    mesh: Mesh = Mesh()
    bend: float = 2.0
    span: float = 1.0
    conductivity: float | None = None


SETTINGS = {
    "main": Setting(),
    "axial": Setting(Mesh(half=12, turn=6, drive=4)),
    "angular": Setting(Mesh(m=2)),
    "order": Setting(Mesh(order=14, mutual=10)),
    "fine": Setting(Mesh(level=4)),
    "tight": Setting(bend=1.5),
    "wide": Setting(bend=3),
    "short": Setting(span=0.5),
    "long": Setting(span=2),
    "copper": Setting(conductivity=58e6),
}
LOADS = {"jacket": COATED, "bare": COATED, "empty": BLOCK, "ptfe": BLOCK, "high": BLOCK}
EPSILON = {"ptfe": 2.1, "high": 10.0}
SOLVER_C = 299.8e6


def solve(load, x, variant="main"):
    """Evaluate one driven system. x is the centerline perimeter in wavelengths."""
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import Jacket, box

    loop, setting = LOADS[load], SETTINGS[variant]
    mesh = setting.mesh
    port = square(loop, mesh, bend=setting.bend, span=setting.span)
    solid = None
    if load in EPSILON:
        size = tuple(v * INCH for v in (2.36, 1.02, 2.60))
        d = mesh.level
        solid = box((0, 0, 0), size, (2 * d, d, 2 * d))
    return DefaultSolver().solve_surfaces(
        port,
        frequency_hz=x * SOLVER_C / loop.perimeter,
        order=mesh.order,
        mutual_order=mesh.mutual,
        conductivity=setting.conductivity,
        jacket=Jacket(loop.jacket_radius, 2.3) if load == "jacket" else None,
        solid=solid,
        epsilon_r=EPSILON.get(load),
    )
