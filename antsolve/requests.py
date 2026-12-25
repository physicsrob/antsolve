"""Immutable NEC programs and the physical requests in execution order."""

import math
from dataclasses import dataclass, field

from .cards import Card, DeckError, _require
from .coupling import Segment
from .kernels.incident import PlaneWave
from .kernels.profile import NEC2, NEC2_CUTOFF
from .model import Cliff, Model, RadialScreen
from .networks import Network
from .ngf import SavedGreen


@dataclass(frozen=True)
class Grid:
    """Axis 0 varies fastest. Angles use degrees and distances use metres.

    Spherical NE/NH controls store (radius, phi, theta). Their sampled
    positions and field components use Cartesian coordinates.
    """

    kind: str
    counts: tuple
    start: tuple
    step: tuple
    vertical_horizontal: bool = False
    average: bool = False
    distance: float = 0.0
    above_ground: bool = False
    mode: int = 0
    directive: bool = False
    normalization: int = 0
    normalization_db: float = 0.0
    cliff: Cliff | None = None
    average_only: bool = False
    report_screen: RadialScreen | None = None

    def _angles(self, axis):
        # RDPAT initializes one increment before the first point. Repeated
        # addition can change whether a near-horizon sample is printed.
        delta = self.step[axis]
        angle = self.start[axis] - delta
        for _ in range(self.counts[axis]):
            angle += delta
            yield angle

    def samples(self):
        if self.kind == "RP":
            for phi in self._angles(1):
                for theta in self._angles(0):
                    if self.mode == 1:
                        # In cylindrical coordinates the first loop varies z.
                        yield self.distance, phi, theta
                    elif not self.above_ground or theta <= 90.01:
                        yield theta, phi
            return
        for i in range(math.prod(self.counts)):
            row = []
            for n, a, d in zip(self.counts, self.start, self.step, strict=True):
                row.append(a + d * (i % n))
                i //= n
            if self.mode == 1:
                radius, phi, theta = row
                phi *= NEC2.radians_per_degree
                theta *= NEC2.radians_per_degree
                rho = radius * math.sin(theta)
                yield rho * math.cos(phi), rho * math.sin(phi), radius * math.cos(theta)
            else:
                yield tuple(row)


@dataclass(frozen=True)
class GreenSource:
    """A WG producer identified by its source line, or an imported file."""

    model: Model
    line: int
    comments: tuple[str, ...]
    external: SavedGreen | None = field(default=None, repr=False)


@dataclass(frozen=True)
class Execution:
    job: int
    ordinal: int
    trigger: Card
    step: int
    model: Model
    kh: float
    frequency_header: bool
    matrix_setup: bool
    new_solution: bool
    currents: tuple[int, ...]
    charges: tuple[int, ...]
    requests: tuple[Grid, ...]
    networks: tuple[Network, ...]
    incident: PlaneWave | None = None
    coupling: tuple[Segment, ...] = ()
    coupling_line: int = 0
    asymmetry: bool = False
    source_kind: int = 0
    impedance_reference: float | None = None
    receiving_segment: int | None = None
    group_size: int = 1
    green: GreenSource | None = None
    # Preserve an explicit one-wavelength cutoff separately from NEC-2's
    # default. Another formulation may integrate all pairs by default.
    kh_explicit: bool = False
    ek_explicit: bool = False

    def _wire_cutoff(self, solver: str) -> float | None:
        """Resolve KH for a fresh operator. A restart inherits its saved controls."""
        if solver == "nec2" or self.kh_explicit or self.kh != NEC2_CUTOFF:
            return self.kh
        return None

    @property
    def writes_green(self):
        return self.trigger.code == "WG"

    @property
    def tags(self):
        return tuple(w.tag for w in self.model.wires for _ in range(w.n))

    @property
    def feeds(self):
        """Pairs of actual wire tag and absolute 1-based segment, in EX order."""
        tags = self.tags
        feeds = []
        for tag, index, _ in self.model.sources:
            number = _selection(tags, tag)[index - 1]
            feeds.append((tags[number - 1], number))
        return tuple(feeds)


@dataclass(frozen=True)
class Program:
    """The connected structures are in GE order, including jobs without actions."""

    source: bytes
    dialect: str
    cards: tuple[Card, ...]
    executions: tuple[Execution, ...]
    near_replacements: tuple[int, ...]
    completed_triggers: tuple[int, ...]
    structures: tuple[Model, ...]


def _selection(tags, tag):
    return tuple(i for i, t in enumerate(tags, 1) if not tag or t == tag)


def _print_rows(c, tags):
    mode, tag, first, last = c.ints
    _require(c, mode in (-2, -1, 0) and not any(c.reals), "unsupported print mode")
    if mode == -1:
        return ()
    if mode == -2 or first == 0:
        return _selection(tags, 0)
    eligible = _selection(tags, tag)
    last = last or first
    _require(c, 1 <= first <= last <= len(eligible), "bad print range", DeckError)
    return eligible[first - 1 : last]


def _plot_request(c):
    """Validate the NEC2DX unit-8 selectors, including its empty-file cases."""
    mode, i, j, k = c.ints
    valid = (
        (mode in (0, 4, 5) and i == j == k == 0)
        or (mode == 1 and 0 <= i <= 2 and 0 <= j <= 4 and k == 0)
        or (mode == 2 and i in (1, 2) and 1 <= j <= 5 and 0 <= k <= 3)
        or (mode == 3 and 1 <= i <= 3 and 0 <= j <= 3 and 0 <= k <= 4)
    )
    _require(c, valid and not any(c.reals), "unsupported PL request")


@dataclass(frozen=True)
class _Frequencies:
    """A pending FR or a single retained frequency, expanded at a trigger."""

    start: float
    count: int = 1
    card: Card | None = None

    @classmethod
    def from_card(cls, c):
        # Both MAIN routines echo all fields but only consume I1/I2 and
        # F1/F2. In particular F3 never sets or limits the last frequency.
        kind, count = c.ints[:2]
        _require(c, kind in (0, 1), "unsupported FR fields")
        _require(c, count >= 0, "negative frequency count", DeckError)
        _require(c, count <= 100_000, "frequency count exceeds implementation limits")
        return cls(c.reals[0], count or 1, c)

    def values(self, dialect):
        # EN, NX or another FR can discard the request before MAIN needs
        # a wavelength. An executed request must pass during preflight.
        if self.card is None:
            yield self.start
            return
        value, step = self.card.reals[:2]
        for i in range(self.count):
            if i:
                if self.card.ints[0] == 1:
                    value *= step
                elif dialect == "fixed-bz":
                    value += step
                else:
                    value = self.start + i * step
            _require(self.card, math.isfinite(value) and value > 0, "invalid frequency", DeckError)
            yield value


def _incidence(card):
    """Expand the incident grid in MAIN order, with theta advancing first."""
    kind, nt, np, option = card.ints
    _require(card, nt >= 0 and np >= 0 and option == 0, "unsupported plane-wave options")
    nt, np = nt or 1, np or 1
    _require(card, nt * np <= 100_000, "incident count exceeds implementation limits")
    start, phi, eta, dt, dp, ratio = card.reals
    for _ in range(np):
        theta = start
        for _ in range(nt):
            _require(
                card,
                math.isfinite(theta) and math.isfinite(phi),
                "incident angle overflow",
                DeckError,
            )
            yield PlaneWave(kind, theta, phi, eta, ratio)
            theta += dt
        phi += dp


def _grid(c, grounded=False, *, dialect="free"):
    mode, a, b, d = c.ints
    f = c.reals
    if c.code == "RP" and mode == 1:
        _require(c, not d and not f[5], "unsupported ground-wave RP option")
        _require(c, f[4] > 0, "ground-wave radius must be positive", DeckError)
        _require(c, min(f[0], f[0] + ((a or 1) - 1) * f[2]) >= 0, "negative ground-wave height")
        grid = Grid("RP", (a or 1, b or 1), f[:2], f[2:4], distance=f[4], mode=1)
    elif c.code == "RP":
        axis, remainder = divmod(d, 1000)
        component, remainder = divmod(remainder, 100)
        directive, averaging = divmod(remainder, 10)
        _require(
            c,
            mode in (0, 2, 3, 4, 5, 6)
            and 0 <= d <= 9999
            and component <= 5
            and f[4] >= 0
            and (component or not f[5]),
            "unsupported RP mode, normalization or gain option",
        )
        if component:
            # RDPAT retains 1,200 samples in the listing and 4 * MAXSEG
            # in the archived NEC2DX build. Refuse silent truncation.
            limit = 1200 if dialect == "fixed-bz" else 20000
            _require(
                c, (a or 1) * (b or 1) <= limit, f"normalized RP table exceeds {limit} samples"
            )
        # MAIN treats the axis and directive digits as switches. RDPAT
        # integrates for any nonzero last digit, hiding samples only for 2.
        average = bool(averaging and a > 1 and b > 1)
        _require(c, not average or (f[2] and f[3]), "zero-area averaging grid", DeckError)
        grid = Grid(
            "RP",
            (a or 1, b or 1),
            f[:2],
            f[2:4],
            bool(axis),
            average,
            f[4],
            grounded,
            mode=mode,
            directive=bool(directive),
            normalization=component,
            normalization_db=f[5],
            average_only=average and averaging == 2,
        )
    elif c.code == "XQ":
        _require(c, mode in (1, 2, 3), "unknown XQ cut")
        grid = Grid(
            "RP", (91, 2 if mode == 3 else 1), (0.0, 90.0 if mode == 2 else 0.0), (1.0, 90.0)
        )
    else:
        _require(c, mode in (0, 1), "unsupported near-field coordinate system")
        grid = Grid(c.code, (a, b, d), f[:3], f[3:], mode=mode)
    # A bare NE or NH still prints its heading and performs any pending
    # solve. Zero counts on RP have already defaulted to one above.
    _require(c, min(grid.counts) >= 0, "invalid observation count", DeckError)
    _require(
        c, math.prod(grid.counts) <= 1_000_000, "observation count exceeds implementation limits"
    )
    for n, start, step in zip(grid.counts, grid.start, grid.step, strict=True):
        _require(c, math.isfinite(start + (n - 1) * step), "grid overflow", DeckError)
        if grid.kind == "RP":
            _require(c, math.isfinite(start - step), "grid overflow", DeckError)
    if grid.above_ground:
        if grid.normalization:
            _require(
                c, all(t <= 90.01 for t in grid._angles(0)), "normalized RP with horizon clipping"
            )
        _require(
            c,
            any(theta <= 90.01 for theta in grid._angles(0)),
            "entire pattern below horizon",
        )
    return grid
