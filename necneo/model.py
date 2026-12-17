"""A wire and surface model at one frequency. Coordinates and radii in metres, frequency in MHz."""

from dataclasses import dataclass, field

from .surfaces import Patch

Point = tuple[float, float, float]


@dataclass(frozen=True)
class Wire:
    tag: int
    n: int
    a: Point
    b: Point
    radius: float
    # Only the first span of a submitted wire has a specification line.
    generated: bool = field(default=False, kw_only=True, compare=False, repr=False)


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
