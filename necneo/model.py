"""A wire and surface model at one frequency. Coordinates and radii in metres, frequency in MHz."""

from dataclasses import dataclass, field, replace

Point = tuple[float, float, float]


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


@dataclass(frozen=True)
class Patch:
    """Centre in metres, unit tangents, area in m² and normal orientation."""

    center: Point
    t1: Point
    t2: Point
    area: float
    sign: float = 1.0
    # Width along t1 divided by width along t2 for rectangular cells.
    # A centre, tangents and area alone do not specify the shape.
    aspect: float | None = None

    @property
    def normal(self) -> Point:
        return tuple(self.sign * x for x in _cross(self.t1, self.t2))


@dataclass(frozen=True)
class Wire:
    tag: int
    n: int
    a: Point
    b: Point
    radius: float
    # Only the first span of a submitted wire has a specification line.
    generated: bool = field(default=False, kw_only=True, compare=False, repr=False)
    # DATAGN preserves the original steps through transformations and cuts.
    # The numerical plan still uses a single uniform span. A caller replacing
    # the endpoints or segment count gets a fresh span via dataclasses.replace.
    _interior: tuple[Point, ...] = field(default=(), init=False, compare=False, repr=False)

    def _with_vertices(self, points, **changes):
        """Build a span with the ordered segment boundaries from the cards."""
        span = replace(self, n=len(points) - 1, a=points[0], b=points[-1], **changes)
        if span.n > 1:
            object.__setattr__(span, "_interior", tuple(points[1:-1]))
        return span


@dataclass(frozen=True)
class RadialScreen:
    """GN radial ground screen, with length and wire radius in metres."""

    count: int
    length: float
    radius: float


@dataclass(frozen=True)
class Cliff:
    """RDPAT second medium, with edge distance and height in metres."""

    permittivity: float
    conductivity: float
    distance: float
    height: float


@dataclass(frozen=True)
class Model:
    """Tag 0 addresses an absolute segment. All deck segment numbers start at 1."""

    wires: tuple[Wire, ...]
    sources: tuple[tuple[int, int, complex], ...]
    f: float
    ground: int = -1
    loads: tuple[tuple[int, int, int, int, float, float, float], ...] = ()
    ek: bool = False
    soil: tuple[float, float] = (13.0, 0.005)

    patches: tuple[Patch, ...] = ()
    patch_connections: tuple[tuple[int, int, int], ...] = ()

    symmetry: int = 0
    cell_patches: int = 0
    cell_segments: int = 0
    ge: int | None = None  # explicit plane interpolation at GE, independent of GN

    screen: RadialScreen | None = None
    suppressed_patches: tuple[int, ...] = ()  # one-based GF patch IDs with zero current

    @property
    def cell_n(self) -> int:
        """Number of wire segments in the historical symmetric cell."""
        return self.cell_segments if self.symmetry and self.cell_segments else self.n

    @property
    def cell_unknowns(self) -> int:
        """Size of the historical symmetric cell in the report."""
        return self.cell_n + 2 * (self.cell_patches if self.symmetry else len(self.patches))

    @property
    def unknowns(self) -> int:
        """One expansion per wire segment, two tangential components per patch."""
        return self.n + 2 * len(self.patches)

    @property
    def n(self) -> int:
        return sum(w.n for w in self.wires)
