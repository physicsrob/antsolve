"""Read complete decks and schedule solves in card order.

The two input dialects are explicit. Preserve the original bytes alongside
the decoded fields. Resolve every job before assembling the first matrix.
A later observation can refer to a previous solution without another solve.
"""

from dataclasses import dataclass, field, replace
from enum import IntEnum
import math
import re
from typing import TYPE_CHECKING

from .coupling import Segment
from .kernels.incident import PlaneWave
from .kernels.profile import NEC2
from .surfaces import build_surfaces
from .transforms import transform_wires
from .topology import connect_wires
from .model import Cliff, Model, RadialScreen
from .networks import Network
from .wire_shapes import expand_wire

if TYPE_CHECKING:
    from .ngf import SavedGreen


class DeckError(ValueError):
    """The line and card are retained for both invalid and unsupported cases."""

    def __init__(self, card, reason):
        self.line, self.code = card.line, card.code
        super().__init__(f"line {card.line} ({card.code}): {reason}")


class Unsupported(DeckError):
    """This card or combination is outside the candidate implementation."""


@dataclass(frozen=True)
class Card:
    line: int
    code: str
    raw: str
    ints: tuple = ()
    reals: tuple = ()


@dataclass(frozen=True)
class Grid:
    """Axis 0 varies fastest. Angular grids use degrees, Cartesian grids metres."""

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
            yield tuple(row)


@dataclass(frozen=True)
class GreenSource:
    """A WG producer identified by its source line, or an imported file."""

    model: Model
    line: int
    comments: tuple[str, ...]
    external: "SavedGreen | None" = field(default=None, repr=False, compare=False)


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
    currents: tuple
    charges: tuple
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
    source: bytes
    dialect: str
    cards: tuple[Card, ...]
    executions: tuple[Execution, ...]
    near_replacements: tuple
    completed_triggers: tuple


GEOMETRY = frozenset("GF GW GA GC GH GE GS SM SP SC GX GM GR".split())
SUPPORTED = GEOMETRY | frozenset("CM CE FR LD GN GD EK KH EX NT TL CP PT PQ PL XQ NE NH RP WG NX EN".split())
CONTROL = SUPPORTED - GEOMETRY - {"CM", "CE"}
DIALECTS = ("free", "fixed-bz")
INT = re.compile(r"[+-]?[0-9]+\.?")
REAL = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?")


def _free_fields(line, n):
    """PARSIT treats runs of commas or spaces as one separator."""
    parts = line[2:].partition("!")[0].replace(",", " ").split()
    m = 7 if n == 2 else 6
    if len(parts) > n + m:
        raise ValueError("too many fields")
    parts += ["0"] * (n + m - len(parts))
    quantities = []
    for j, token in enumerate(parts):
        if j < n:
            if not INT.fullmatch(token):
                raise ValueError(f"invalid integer field {j+1}")
            quantities.append(int(token.removesuffix(".")))
            continue
        # These ports insert a point before E in an integer mantissa.
        # They do not make that adjustment for D or a bare signed power.
        # A literal point enables both the D and signed-power forms.
        if "." in token and not REAL.fullmatch(token):
            token = re.sub(r"(?<=[0-9.])([+-][0-9]+)$", r"E\1", token)
        if not REAL.fullmatch(token) or ("D" in token.upper() and "." not in token):
            raise ValueError(f"invalid real field {j+1-n}")
        quantities.append(float(token.upper().replace("D", "E")))
    return tuple(quantities[:n]), tuple(quantities[n:])


def fixed_real(text, places):
    """Decode a processed F10.5 or E10.3, including a missing decimal point."""
    token = text.replace(" ", "") or "0"
    match = re.fullmatch(
        r"([+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+))(?:(?:[EeDd]([+-]?[0-9]+))|([+-][0-9]+))?",
        token,
    )
    if not match:
        raise ValueError(f"Bad fixed real {text!r}")
    mantissa, explicit, signed = match.groups()
    exponent = int(explicit or signed or 0)
    if "." not in mantissa:
        exponent -= places
    return float(f"{mantissa}e{exponent}")


def _fixed_fields(line, n):
    """Decode the tested Fortran fields. A comma ends a GNU numeric edit early."""
    widths = [3] + [5] * (n - 1) + [10] * (7 if n == 2 else 6)
    cursor = 2
    ints, reals = [], []
    for j, w in enumerate(widths):
        text = line[cursor : cursor + w].ljust(w)
        text, comma, _ = text.partition(",")
        cursor += len(text) + bool(comma)
        token = text.lstrip(" ").replace(" ", "0") or "0"
        if j < n:
            if not re.fullmatch(r"[+-]?[0-9]+", token):
                raise ValueError(f"invalid integer field {j+1}")
            ints.append(int(token))
        else:
            reals.append(fixed_real(token, 5 if n == 2 else 3))
    return tuple(ints), tuple(reals)


def _card(number, raw, dialect):
    key = raw[:2].upper()
    c = Card(number, key, raw)
    width = 80
    if len(raw) > width and raw[width:].strip(" "):
        raise Unsupported(c, f"content beyond column {width}")
    if any(not 32 <= ord(ch) <= 126 for ch in raw):
        raise DeckError(c, "expected printable ASCII")
    if key not in SUPPORTED or (key in ("GH", "PL") and dialect != "free"):
        raise Unsupported(c, "card outside the interpreter")
    if dialect != "free" and raw[:2] != key:
        raise DeckError(c, "fixed card label must be uppercase")
    if key in ("CM", "CE"):
        return c
    n = 2 if key in GEOMETRY else 4
    try:
        if dialect == "free":
            ints, reals = _free_fields(raw[:width], n)
        else:
            ints, reals = _fixed_fields(raw[:width], n)
    except (ValueError, OverflowError) as e:
        raise DeckError(c, str(e)) from e
    if any(abs(i) > 2147483647 for i in ints) or not all(map(math.isfinite, reals)):
        raise DeckError(c, "out-of-range value")
    if key == "GE" and ints[1] and dialect != "free":
        raise Unsupported(c, "geometry plot requires the free dialect")
    return Card(number, key, raw, ints, reals)


def _selection(tags, tag):
    return tuple(i for i, t in enumerate(tags, 1) if not tag or t == tag)


def _require(card, ok, reason, error=Unsupported):
    if not ok:
        raise error(card, reason)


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


def _frequencies(c):
    kind, count, a, b = c.ints
    start, step, *unused = c.reals
    _require(c, kind in (0, 1) and not (a or b or any(unused)), "unsupported FR fields")
    _require(c, count >= 0, "negative frequency count", DeckError)
    _require(c, count <= 100_000, "frequency count exceeds implementation limits")
    value = start
    for i in range(count or 1):
        if i:
            value = start + i * step if kind == 0 else value * step
        _require(c, math.isfinite(value) and value > 0, "invalid frequency", DeckError)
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


def _grid(c, grounded=False):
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
            and axis in (0, 1)
            and component <= 5
            and directive in (0, 1)
            and averaging in (0, 1)
            and f[4] >= 0
            and (component or not f[5]),
            "unsupported RP mode, normalization or gain option",
        )
        if component:
            _require(c, (a or 1) * (b or 1) <= 1200, "normalized RP table exceeds 1200 samples")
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
        )
    elif c.code == "XQ":
        _require(c, mode in (1, 2, 3), "unknown XQ cut")
        grid = Grid(
            "RP", (91, 2 if mode == 3 else 1), (0.0, 90.0 if mode == 2 else 0.0), (1.0, 90.0)
        )
    else:
        _require(c, mode == 0, "only Cartesian near fields")
        grid = Grid(c.code, (a, b, d), f[:3], f[3:])
    _require(c, min(grid.counts) > 0, "invalid observation count", DeckError)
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


class _Stage(IntEnum):
    """NEC2DX MAIN's IGO restart points for the voltage-driven subset."""

    FREQUENCY = 1
    MATRIX = 2
    SOURCES = 3
    AFTER_SOLVE = 4
    AFTER_NEAR = 5


class _Job:
    def __init__(self, job, dialect="free", available=None):
        self.job = job
        self.dialect = dialect
        self.available = available
        self.green = None
        self.comments = []
        self.saved_wires = 0
        self.wire_symmetry = self.cell_segments = 0
        self.has_surfaces = False
        self.phase = "comments"
        self.wires, self.drives, self.loads = [], [], []
        self.networks = []
        self.coupling = ()
        self.coupling_line = 0
        self.asymmetry = False
        self.source_kind = 0
        self.impedance_reference = None
        self.receiving_segment = None
        self.incidents = ()
        self.active_wave = None
        self.incident_counts = (0, 0)
        self.geometry = []
        self.pending_gw = None
        self.ground, self.soil = -1, (13.0, 0.005)
        self.screen = self.cliff = None
        self.finite_ground_setup = False
        self.ek, self.kh = False, 1.0
        self.freqs = (299.8,)
        self.near = self.far = None
        self.near_replacements = []
        self.completed_triggers = []
        self.charges = ()
        self.group = None
        self.stage = _Stage.FREQUENCY
        self.solved = None
        self.ordinal = 0

    def accept(self, c):
        key, i, f = c.code, c.ints, c.reals
        if self.phase == "comments":
            _require(c, key in ("CM", "CE"), "expected CM or CE", DeckError)
            self.comments[4:] = []
            self.comments.append(c.raw[2:80 if self.dialect == "fixed-bz" else 78].rstrip())
            if key == "CE":
                self.phase = "geometry"
            return
        if self.phase == "geometry":
            if self.pending_gw is not None and key != "GC":
                raise DeckError(c, "zero-radius GW must be followed immediately by GC")
            _require(c, key in GEOMETRY, "expected geometry and GE", DeckError)
            if key == "GF":
                _require(c, not self.geometry, "GF must be the first geometry card", DeckError)
                _require(c, i[0] in (0, 1) and not any(i[1:] + f), "unsupported GF fields")
                _require(c, self.available, "GF needs a preceding WG or a supplied file", DeckError)
                self.green = self.available
                saved = self.green.model
                self.wires.extend(saved.wires)
                self.has_surfaces = bool(saved.patches)
                self.saved_wires = len(saved.wires)
                self.freqs = (saved.f,)
                self.ground, self.soil = saved.ground, saved.soil
                self.screen = saved.screen
                self.geometry.append(c)
                return
            if key != "GE":
                self.geometry.append(c)
            if key in ("GX", "GM", "GR"):
                _require(c, self.wires or self.has_surfaces, "empty geometry", DeckError)
                if len(self.wires) > self.saved_wires:
                    self.wire_symmetry, self.cell_segments = transform_wires(
                        c,
                        self.wires,
                        self.saved_wires,
                        self.dialect,
                        self.wire_symmetry,
                        self.cell_segments,
                    )
                return
            if key in ("SP", "SM", "SC"):
                self.has_surfaces = True
                self.wire_symmetry = self.cell_segments = 0
                return
            if key in ("GW", "GA", "GH", "GC"):
                self.wire_symmetry = self.cell_segments = 0
                if key == "GW" and not f[6]:
                    self.pending_gw = c
                    return
                remaining = 4096 - sum(w.n for w in self.wires)
                if key == "GC":
                    _require(c, self.pending_gw, "GC without a zero-radius GW", DeckError)
                    self.wires.extend(expand_wire(self.pending_gw, remaining, c))
                    self.pending_gw = None
                else:
                    self.wires.extend(expand_wire(c, remaining))
                return
            if key == "GS":
                _require(c, len(self.geometry) > 1, "empty geometry", DeckError)
                _require(c, not any(i + f[1:]) and f[0] > 0, "unsupported scale")

                def scale(point):
                    result = tuple(x * f[0] for x in point)
                    _require(c, all(map(math.isfinite, result)), "scale overflow", DeckError)
                    return result

                self.wires[self.saved_wires :] = [
                    replace(w, a=scale(w.a), b=scale(w.b), radius=scale((w.radius,))[0])
                    for w in self.wires[self.saved_wires :]
                ]
                return
            _require(c, i[0] in (-1, 0, 1) and i[1] in (0, 1, 2) and not any(f), "unsupported GE")
            self.ge = i[0]
            _require(
                c,
                sum(w.n for w in self.wires) <= 4096,
                "segment count exceeds implementation limits",
            )
            _require(c, self.geometry, "empty geometry", DeckError)
            self.wires = connect_wires(c, self.wires, self.ge)
            if self.ge and self.wire_symmetry == 2:
                self.cell_segments *= 2
                if self.cell_segments == sum(w.n for w in self.wires):
                    self.wire_symmetry = self.cell_segments = 0
            if self.saved_wires or (self.ge and abs(self.wire_symmetry) > 2):
                self.wire_symmetry = self.cell_segments = 0
            self.surface = build_surfaces(
                self.geometry, self.wires, wire_symmetry=self.wire_symmetry,
                saved=self.green.model if self.green else None,
            )
            if self.green:
                self.wire_symmetry = self.cell_segments = 0
            _require(c, not (self.ge and self.surface.symmetry), "grounded patch symmetry")
            _require(c, self.wires or self.surface.patches, "empty geometry", DeckError)
            self.tags = tuple(w.tag for w in self.wires for _ in range(w.n))
            self.currents = _selection(self.tags, 0)
            self.phase = "control"
            return
        _require(c, key in CONTROL, "expected a control card", DeckError)
        if self.green and key in ("FR", "GN", "WG"):
            raise DeckError(c, f"{key} is not permitted after GF")
        if key == "WG":
            yield self._save(c)
            return
        if key in ("NX", "EN"):
            _require(c, not any(i + f), "non-empty terminator")
            # Pending observations can be discarded at termination. The
            # control card still appears in the transcript.
            _require(c, self.ordinal, "no calculation requested", DeckError)
            self.phase = "closed"
            return
        if key == "PL":
            # Like PT, this changes output only. The original declaration
            # group remains open until a controller that changes IFLOW.
            _plot_request(c)
            return
        if key in ("PQ", "PT"):
            if key == "PQ":
                self.charges = _print_rows(c, self.tags)
            elif i[0] == 2:
                _require(
                    c, not any(f) and i[2] > 0 and i[3] in (0, i[2]), "PT 2 requires one segment"
                )
                eligible = _selection(self.tags, i[1])
                _require(c, i[2] <= len(eligible), "PT 2 segment outside geometry", DeckError)
                self.receiving_segment = eligible[i[2] - 1]
                self.currents = ()
            else:
                self.receiving_segment = None
                self.currents = _print_rows(c, self.tags)
            return
        if key in ("XQ", "RP", "NE", "NH"):
            yield from self._commit(c)
            return
        prev, self.group = self.group, key
        if key == "CP":
            _require(c, not any(f), "nonempty CP real fields")
            if prev != "CP":
                self.coupling = ()
            self.coupling_line = c.line
            if not i[1]:
                _require(c, not any(i), "nonempty CP cancellation")
                return
            for tag, ordinal in (i[:2], i[2:]):
                if not ordinal:
                    _require(c, not tag, "CP tag without a segment")
                    continue
                eligible = _selection(self.tags, tag)
                _require(c, 1 <= ordinal <= len(eligible), "CP segment outside geometry", DeckError)
                number = eligible[ordinal - 1]
                _require(c, all(s[2] != number for s in self.coupling), "duplicate CP target")
                _require(c, len(self.coupling) < 5, "more than five CP targets")
                self.coupling += ((tag, ordinal, number),)
            return
        if key in ("EK", "KH", "GN") or (key == "LD" and prev != "LD"):
            self.stage = min(self.stage, _Stage.MATRIX)
        if key == "EX":
            if prev != "EX":
                self.drives.clear()
                self.incidents = ()
                self.fed = set()
                self.stage = min(self.stage, _Stage.SOURCES)
            if self.drives and (self.source_kind == 5 or i[0] == 5):
                raise Unsupported(c, "only a single discontinuity source is supported")
            self.source_kind = i[0]
            self.asymmetry = i[3] == 10
            self.impedance_reference = f[2] if i[3] == 1 else None
            if i[0] in (1, 2, 3):
                # XQ 1..3 can leave EX open after a solve. MAIN then retains
                # the old currents while RDPAT sees the pending EX settings.
                _require(
                    c,
                    self.stage <= _Stage.SOURCES,
                    "incident EX appended to a solved, open excitation group",
                )
                self.incident_counts = i[1:3]
                self.drives.clear()
                self.fed.clear()
                self.incidents = tuple(_incidence(c))
                return
            _require(c, not self.incidents, "voltage and plane wave in one excitation group")
            _require(
                c,
                i[0] in (0, 5)
                and (i[3] == 0 or (i[3] == 10 and i[0] == 0) or (i[3] == 1 and f[2] >= 0))
                and not any(f[3:])
                and (not f[2] or i[3] == 1),
                "unsupported excitation or source option",
            )
            eligible = _selection(self.tags, i[1])
            _require(c, 1 <= i[2] <= len(eligible), "source outside geometry", DeckError)
            feed = eligible[i[2] - 1]
            _require(c, feed not in self.fed, "duplicate excitation on the same segment")
            self.fed.add(feed)
            v = complex(*f[:2])
            self.drives.append((i[1], i[2], v if abs(v) >= 1e-20 else 1 + 0j))
        elif key in ("NT", "TL"):
            # Both kinds belong to one declaration group. PT/PQ do not
            # close it. A new group changes the drive, not the wire matrix.
            self.group = "network"
            if prev != "network":
                self.networks.clear()
                self.stage = min(self.stage, _Stage.SOURCES)
                if i[1] == -1:
                    _require(c, not any((i[0], *i[2:], *f)), "nonempty network cancellation")
                    return
            terminals = []
            for tag, index in (i[:2], i[2:]):
                eligible = _selection(self.tags, tag)
                _require(
                    c, 1 <= index <= len(eligible), "network terminal outside geometry", DeckError
                )
                terminals.append(eligible[index - 1])
            _require(c, terminals[0] != terminals[1], "identical terminals", DeckError)
            _require(c, key != "TL" or f[0] != 0, "zero line impedance", DeckError)
            self.networks.append(Network(key, *terminals, f))
        elif key == "FR":
            self.freqs = tuple(_frequencies(c))
            self.stage = _Stage.FREQUENCY
        elif key == "EK":
            _require(c, i[0] in (-1, 0) and not any(i[1:] + f), "unsupported EK fields")
            self.ek = i[0] == 0
        elif key == "KH":
            _require(c, not any(i + f[1:]) and f[0] > 0, "unsupported KH fields")
            self.kh = f[0]
        elif key == "LD":
            if prev != "LD":
                self.loads.clear()
            kind, tag, first, last = i
            if kind == -1 and prev != "LD":
                _require(c, not any(i[1:] + f), "nonempty LD cancellation")
                return
            _require(c, kind in range(6) and not any(f[3:]), "unsupported load type or option")
            if kind == 4:
                _require(c, not f[2], "unused LD 4 parameter")
            if kind == 5:
                _require(c, f[0] > 0 and not any(f[1:]), "unsupported conductivity")
            start = self.green.model.n if self.green else 0
            count = len(_selection(self.tags[start:] if tag else self.tags, tag))
            if not tag and first:
                _require(c, first > start, "cannot change a load on a saved segment", DeckError)
            last = last or first
            _require(
                c,
                count and ((first == last == 0) or 1 <= first <= last <= count),
                "load outside geometry",
                DeckError,
            )
            self.loads.append((kind, tag, first, last, *f[:3]))
        elif key == "GD":
            # Only RDPAT reads a second medium. Like a change of observation
            # grid, GD leaves the matrix and the most recent currents intact.
            _require(c, not any(i + f[4:]), "unused GD fields")
            self.cliff = Cliff(*f[:4])
        elif key == "GN":
            self.ground, count = i[:2]
            _require(c, self.ground in (-1, 0, 1, 2) and not any(i[2:]), "unsupported ground option")
            self.screen = None
            if self.ground in (0, 2):
                _require(c, f[0] > 0, "unsupported soil")
                self.soil = f[:2]
            if count:
                _require(c, self.ground == 0, "a radial screen requires GN 0")
                _require(c, count > 0 and min(f[2:4]) > 0, "invalid radial screen", DeckError)
                _require(c, not any(f[4:]), "use GD for a second medium with a radial screen")
                self.screen = RadialScreen(count, *f[2:4])
            elif self.ground != -1:
                # GN without a screen reassigns the whole second-medium record.
                self.cliff = Cliff(*f[2:]) if any(f[2:]) else None
            else:
                _require(c, not any(f[2:]), "unexpected second medium")
        else:
            raise Unsupported(c, "missing card handler")

    def _check_ground(self, c):
        # GE concerns connections. GN independently requests a ground model.
        if self.ground == -1 and self.ge != 1:
            return
        for w in self.wires:
            z = min(w.a[2], w.b[2])
            _require(c, z >= 0, "wire below ground", DeckError)
            _require(
                c, z > 0 or self.ground == 1 or (self.ground == 0 and self.ge == 1),
                "unverified ground contact",
            )
            _require(c, max(w.a[2], w.b[2]) > 0, "wire in ground plane", DeckError)

    def _model(self, freq, sources):
        if self.ground in (0, 2) and self.soil[1] < 0:
            # MAIN converts an imaginary permittivity once at matrix setup.
            self.soil = (self.soil[0], -self.soil[1] / (NEC2.soil_loss * NEC2.wavelength(freq)))
        self.finite_ground_setup |= self.ground in (0, 2)
        return Model(
            tuple(self.wires), sources, freq, self.ground, self.active_loads, self.ek, self.soil,
            self.surface.patches, self.surface.connections,
            self.wire_symmetry or self.surface.symmetry, self.surface.cell_patches, self.cell_segments, ge=self.ge,
            suppressed_patches=self.surface.suppressed, screen=self.screen,
        )

    def _save(self, c):
        """WG prepares the structure without requiring a right-hand side."""
        _require(c, not any(c.ints + c.reals), "unsupported WG fields")
        _require(c, len(self.freqs) == 1, "WG requires one frequency")
        self._check_ground(c)
        _require(c, not (self.surface.connections and self.ek), "EK at a patch contact")
        setup = self.stage <= _Stage.MATRIX
        if setup:
            self.active_loads = tuple(self.loads)
        model = self._model(self.freqs[0], ())
        self.available = GreenSource(model, c.line, tuple(self.comments))
        self.ordinal += 1
        event = Execution(
            self.job, self.ordinal, c, 1, model, self.kh, self.stage == _Stage.FREQUENCY,
            setup, False, (), (), (), (), green=self.available,
        )
        self.group = "WG"
        if setup:
            self.stage = _Stage.SOURCES
        return event

    def _commit(self, c):
        # IFLOW selects card grouping independently of the restart stage.
        # A nonzero XQ sets a cut but leaves the group open. An appended
        # EX/LD can consequently be pending while the previous solution or
        # factorization remains active. See the sequence probes.
        sweep = len(self.freqs) > 1
        previous_near = self.group in ("NE", "NH", "XQ_WITH_NEAR")
        if c.code in ("NE", "NH"):
            if sweep and self.group in ("NE", "NH"):
                self.near_replacements.append(c.line)
            self.group = c.code
            self.near = _grid(c)
            if sweep:
                return
        elif c.code == "XQ":
            _require(c, not any(c.ints[1:] + c.reals), "unsupported XQ fields")
            if c.ints[0]:
                _grid(c)
                self.far = c
            elif self.group == "RP" or (not sweep and previous_near):
                return
            else:
                self.group = "XQ_WITH_NEAR" if previous_near else "XQ"
        else:
            self.group = "RP"
            _grid(c)
            self.far = c
        _require(c, self.drives or self.incidents, "execution without a source", DeckError)
        if self.source_kind == 5:
            _require(
                c,
                len(self.wires) == 1
                and not self.surface.patches
                and self.ground == -1
                and not self.ek
                and not self.networks
                and not self.coupling
                and all(ld[0] == 5 for ld in self.loads)
                and 1 < self.drives[0][1] < len(self.tags),
                "EX 5 requires a single free-space wire with an interior feed and optional LD 5",
            )
        if self.impedance_reference is not None:
            _require(
                c,
                len(self.drives) == 1
                and not self.networks
                and not self.coupling
                and not self.surface.patches
                and len(self.freqs) <= 40,
                "impedance summary requires one wire feed and at most 40 frequencies",
            )
        if self.receiving_segment:
            _require(
                c,
                self.incidents
                and min(self.incident_counts) > 0
                and not sweep
                and not self.surface.patches
                and not self.charges
                and c.code == "XQ"
                and not c.ints[0]
                and self.stage <= _Stage.SOURCES
                and len(self.incidents) <= 200
                and self.near is None
                and self.far is None,
                "PT 2 requires a single-frequency incident wire sweep with positive counts, at most 200 waves and plain XQ",
            )
        if self.asymmetry:
            _require(
                c,
                self.networks and not self.surface.patches,
                "admittance diagnostic requires a wire network",
            )
        if self.coupling:
            _require(c, len(self.coupling) >= 2, "CP requires at least two targets")
            _require(
                c,
                not (sweep or self.incidents or self.networks),
                "CP expects single-frequency voltage drives without networks",
            )
        if self.incidents:
            _require(c, not self.networks, "networks with incident waves")
            _require(
                c,
                len(self.incidents) * len(self.freqs) <= 100_000,
                "frequency and incidence count exceeds implementation limits",
            )
            if len(self.incidents) > 1:
                _require(
                    c,
                    self.near is None and self.stage <= _Stage.SOURCES,
                    "multiple incidences with retained or near observations",
                )
        self._check_ground(c)
        if self.surface.patches:
            if self.ground != -1:
                _require(
                    c,
                    all(p.center[2] > 0 for p in self.surface.patches),
                    "patch at or below ground",
                )
            _require(c, not (self.surface.connections and self.ek), "EK at a patch contact")
        start = self.stage
        solve = start <= _Stage.SOURCES
        # An ordinary solve-only XQ goes straight to the next frequency.
        # Entering at AFTER_SOLVE on the next request also checks pending
        # near fields. A single-frequency near field returns before the RP.
        skip_fields = solve and self.group == "XQ"
        self.stage = _Stage.AFTER_SOLVE if skip_fields else _Stage.AFTER_NEAR
        requests = []
        if not skip_fields:
            take_near = start != _Stage.AFTER_NEAR or c.code in ("NE", "NH")
            if take_near and self.near:
                requests.append(self.near)
                self.near = None
            if self.far and (sweep or not requests):
                # A deferred RP sees the ground in effect at observation.
                observation = _grid(self.far, self.ground != -1)
                if observation.normalization or observation.directive:
                    _require(
                        self.far, not self.incidents, "directive or normalized scattering table"
                    )
                if observation.mode >= 2:
                    _require(self.far, self.ground != -1, "RP 2-6 requires ground")
                    if observation.mode >= 4:
                        _require(
                            self.far, self.screen is not None, "RP 4-6 requires a radial screen", DeckError
                        )
                    if observation.mode != 4:
                        _require(
                            self.far,
                            self.cliff is not None and self.cliff.permittivity > 0,
                            "RP 2, 3, 5 or 6 requires a second medium",
                            DeckError,
                        )
                        observation = replace(observation, cliff=self.cliff)
                if observation.mode == 1:
                    _require(
                        self.far,
                        not self.surface.patches and not self.incidents,
                        "RP 1 requires voltage-driven wire geometry",
                    )
                    # MAIN retains ZRATI from the last finite ground setup
                    # when a GN 1 card subsequently selects a perfect ground.
                    _require(
                        self.far,
                        not (self.ground == 1 and self.finite_ground_setup),
                        "RP 1 over perfect ground after a finite ground solve",
                    )
                requests.append(observation)
                self.far = None
        for step, freq in enumerate(self.freqs, 1):
            if solve:
                if start <= _Stage.MATRIX:
                    self.active_loads = tuple(self.loads)
                self.active_networks = tuple(self.networks)
                self.active_source_kind = self.source_kind
                self.solved = self._model(freq, tuple(self.drives))
            if not solve and not requests:
                continue
            # One solve per incidence. A changed wave changes only the
            # right-hand side. A later observation keeps the solved wave.
            waves = (self.incidents or (None,)) if solve else (self.active_wave,)
            for index, wave in enumerate(waves):
                self.active_wave = wave
                self.ordinal += 1
                yield Execution(
                    self.job,
                    self.ordinal,
                    c,
                    step,
                    self.solved,
                    self.kh,
                    index == 0 and start == _Stage.FREQUENCY,
                    index == 0 and start <= _Stage.MATRIX,
                    solve,
                    self.currents,
                    self.charges,
                    tuple(requests),
                    self.active_networks,
                    wave,
                    self.coupling,
                    self.coupling_line,
                    asymmetry=self.asymmetry,
                    source_kind=self.active_source_kind,
                    impedance_reference=self.impedance_reference if sweep else None,
                    receiving_segment=self.receiving_segment,
                    group_size=len(waves) * len(self.freqs),
                    green=self.green,
                )
        # A completed sweep leaves the last solution active for later fields.
        if not sweep or self.impedance_reference is not None:
            self.completed_triggers.append(c.line)
        self.freqs = self.freqs[-1:]


def parse_program(data: bytes | str, *, dialect: str = "free", green: "SavedGreen | None" = None) -> Program:
    """Return a complete sequence or raise with source location before solving."""
    if dialect not in DIALECTS:
        raise ValueError("Choose 'free' or 'fixed-bz' explicitly")
    if not isinstance(data, (bytes, str)):
        raise TypeError("deck must be bytes or str")
    source = data.encode("utf-8") if isinstance(data, str) else data
    available = None
    if green is not None:
        from .ngf import SavedGreen
        if not isinstance(green, SavedGreen) or green.dialect != dialect:
            raise ValueError("expected a saved Green's function matching the input dialect")
        available = GreenSource(green.model, 0, green.comments, green)
    job = _Job(1, dialect, available)
    cards, events, near_replacements, completed_triggers = [], [], [], []
    if b"\r" in source.replace(b"\r\n", b""):
        raise DeckError(Card(1, "??", ""), "expected LF or CRLF records")
    for number, raw in enumerate(source.splitlines(), 1):
        try:
            c = _card(number, raw.decode("ascii"), dialect)
        except UnicodeError as exc:
            raise DeckError(Card(number, "??", ""), "expected ASCII input") from exc
        if job.phase == "closed":
            raise DeckError(c, "data after EN")
        cards.append(c)
        events.extend(job.accept(c))
        if c.code in ("NX", "EN"):
            near_replacements.extend(job.near_replacements)
            completed_triggers.extend(job.completed_triggers)
        if c.code == "NX":
            job = _Job(job.job + 1, dialect, job.available)
    if job.pending_gw is not None:
        raise DeckError(job.pending_gw, "zero-radius GW requires GC")
    if job.phase != "closed":
        raise DeckError(Card(len(cards) + 1, "EOF", ""), "missing EN")
    return Program(
        source,
        dialect,
        tuple(cards),
        tuple(events),
        tuple(near_replacements),
        tuple(completed_triggers),
    )
