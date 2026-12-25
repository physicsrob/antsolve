"""Read complete decks and schedule solves in card order.

The two input dialects are explicit. Preserve the original bytes alongside
the decoded fields. Resolve every job before assembling the first matrix.
A later observation can refer to a previous solution without another solve.
"""

from dataclasses import replace
from enum import IntEnum
from numbers import Integral

from .cards import CONTROL, DIALECTS, Card, DeckError, Unsupported, _require, read_cards
from .kernels.profile import NEC2, NEC2_CUTOFF
from .model import Cliff, Model, RadialScreen
from .networks import Network
from .ngf import SavedGreen
from .requests import (
    Execution,
    GreenSource,
    Program,
    _Frequencies,
    _grid,
    _incidence,
    _plot_request,
    _print_rows,
    _selection,
)
from .structure import GeometryBuilder

# Allow ten maximum-size sweeps by default. A caller can raise this total
# independently of the existing 100,000-action constraint on each sweep.
_DEFAULT_MAX_ACTIONS = 1_000_000


class _ActionBudget:
    """Count the complete deck, including saves, observations and later NX jobs."""

    def __init__(self, limit):
        if limit is not None and (
            isinstance(limit, bool) or not isinstance(limit, Integral) or limit < 1
        ):
            raise ValueError("max_actions must be a positive integer or None")
        self.limit = int(limit) if limit is not None else None
        self.count = 0

    def reserve(self, card, count):
        self.count += count
        if self.limit is not None and self.count > self.limit:
            raise Unsupported(
                card,
                f"this request would bring the deck to {self.count} actions, "
                f"exceeding max_actions={self.limit}. Split the sweep or raise the limit.",
            )


class _Stage(IntEnum):
    """NEC2DX MAIN's IGO restart points for the voltage-driven subset."""

    FREQUENCY = 1
    MATRIX = 2
    SOURCES = 3
    AFTER_SOLVE = 4
    AFTER_NEAR = 5


class _Job:
    def __init__(self, job, budget, dialect="free", available=None, last_screen=None):
        self.job = job
        self.budget = budget
        self.dialect = dialect
        self.available = available
        self.green = None
        self.comments = []
        self.geometry = GeometryBuilder(dialect)
        self.phase = "comments"
        self.drives, self.loads = [], []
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
        self.ground, self.soil = -1, (13.0, 0.005)
        self.screen = self.cliff = None
        # RDPAT prints the previous dimensions even after MAIN clears NRADL.
        self.last_screen = last_screen or RadialScreen(0, 0.0, 0.0)
        self.finite_ground_setup = False
        self.ek, self.kh = False, NEC2_CUTOFF
        self.kh_explicit = False
        self.ek_explicit = False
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
            self.comments.append(c.raw[2 : 80 if self.dialect == "fixed-bz" else 78].rstrip())
            if key == "CE":
                self.phase = "geometry"
            return
        if self.phase == "geometry":
            template = self.geometry.add(c, self.available.model if self.available else None)
            if template is None:
                return
            self.structure = template
            if self.geometry.saved is not None:
                self.green = self.available
            self.freqs = _Frequencies(template.f)
            self.ground, self.soil, self.screen = template.ground, template.soil, template.screen
            if self.screen is not None:
                self.last_screen = self.screen
            self.tags = tuple(w.tag for w in template.wires for _ in range(w.n))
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
            # MAIN echoes the fields, then branches on the mnemonic alone.
            # Pending observations can be discarded at termination.
            _require(c, self.ordinal or not self.green, "GF without a calculation")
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
            self._couple(c, prev)
            return
        if key in ("EK", "KH", "GN") or (key == "LD" and prev != "LD"):
            self.stage = min(self.stage, _Stage.MATRIX)
        if key == "EX":
            self._excite(c, prev)
        elif key in ("NT", "TL"):
            self._network(c, prev)
        elif key == "FR":
            self.freqs = _Frequencies.from_card(c)
            self.stage = _Stage.FREQUENCY
        elif key == "EK":
            # MAIN 320 sets IEXK unconditionally, then clears it for -1.
            # Some public decks explicitly use 1 for the enabled setting.
            self.ek = i[0] != -1
            self.ek_explicit = True
        elif key == "KH":
            _require(c, not any(i + f[1:]) and f[0] > 0, "unsupported KH fields")
            self.kh = f[0]
            self.kh_explicit = True
        elif key == "LD":
            self._load(c, prev)
        elif key == "GD":
            # Only RDPAT reads a second medium. Like a change of observation
            # grid, GD leaves the matrix and the most recent currents intact.
            _require(c, not any(i + f[4:]), "unused GD fields")
            self.cliff = Cliff(*f[:4])
        elif key == "GN":
            self._environment(c)
        else:
            raise Unsupported(c, "missing card handler")

    def _couple(self, c, prev):
        i, f = c.ints, c.reals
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

    def _excite(self, c, prev):
        i, f = c.ints, c.reals
        if prev != "EX":
            self.drives.clear()
            self.incidents = ()
            self.fed = set()
            self.stage = min(self.stage, _Stage.SOURCES)
        if self.drives and (self.source_kind == 5 or i[0] == 5):
            raise Unsupported(c, "only a single discontinuity source is supported")
        self.source_kind = i[0]
        self.asymmetry = i[3] == 10
        # MAIN 207 uses F3 only for impedance normalization. A nonpositive
        # reference selects the sweep maximum. F4–F6 belong to incident waves.
        self.impedance_reference = max(0.0, f[2]) if i[3] == 1 else None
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
        _require(c, i[0] in (0, 5), "unsupported excitation type")
        _require(
            c,
            i[3] in (0, 1) or (i[0] == 0 and i[3] == 10),
            "unsupported voltage source option",
        )
        eligible = _selection(self.tags, i[1])
        _require(c, 1 <= i[2] <= len(eligible), "source outside geometry", DeckError)
        feed = eligible[i[2] - 1]
        _require(c, feed not in self.fed, "duplicate excitation on the same segment")
        self.fed.add(feed)
        v = complex(*f[:2])
        self.drives.append((i[1], i[2], v if abs(v) >= 1e-20 else 1 + 0j))

    def _network(self, c, prev):
        key, i, f = c.code, c.ints, c.reals
        # Both kinds belong to one declaration group. PT/PQ do not
        # close it. A new group changes the drive, not the wire matrix.
        self.group = "network"
        if prev != "network":
            self.networks.clear()
            self.stage = min(self.stage, _Stage.SOURCES)
            if i[1] == -1:
                _require(c, not any((i[0], *i[2:], *f)), "nonempty network cancellation")
                return
        # MAIN checks the declaration count even when EN follows without
        # a solve. NT and TL share one array in both reference profiles.
        _require(c, len(self.networks) < 30, "network group exceeds 30 cards")
        terminals = []
        for tag, index in (i[:2], i[2:]):
            eligible = _selection(self.tags, tag)
            _require(c, 1 <= index <= len(eligible), "network terminal outside geometry", DeckError)
            terminals.append(eligible[index - 1])
        _require(c, terminals[0] != terminals[1], "identical terminals", DeckError)
        _require(c, key != "TL" or f[0] != 0, "zero line impedance", DeckError)
        self.networks.append(Network(key, *terminals, f))

    def _load(self, c, prev):
        kind, tag, first, last = c.ints
        f = c.reals
        if prev != "LD":
            self.loads.clear()
            if kind == -1:
                return
        capacity = 30 if self.dialect == "fixed-bz" else 300
        _require(c, len(self.loads) < capacity, f"load group exceeds {capacity} cards")
        _require(c, kind in range(6), "unsupported load type or option")
        # MAIN echoes all six reals and stores F1–F3. LOAD and PRNT use
        # only F1 for wire conductivity and F1–F2 for fixed impedance.
        if kind == 5:
            _require(c, f[0] > 0, "unsupported conductivity")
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

    def _environment(self, c):
        i, f = c.ints, c.reals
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
            self.last_screen = self.screen
        elif self.ground != -1:
            # GN without a screen reassigns the whole second-medium record.
            self.cliff = Cliff(*f[2:]) if any(f[2:]) else None
        else:
            _require(c, not any(f[2:]), "unexpected second medium")

    def _check_ground(self, c):
        if self.structure.patches:
            if self.ground != -1:
                _require(
                    c,
                    all(p.center[2] > 0 for p in self.structure.patches),
                    "patch at or below ground",
                )
            _require(c, not (self.structure.patch_connections and self.ek), "EK at a patch contact")
        # GE 1 has already checked and connected the ends at the plane.
        # Only a GN preceding this trigger adds an electrical ground model.
        if self.ground == -1:
            return
        # CONECT applies the continuation's GE even to the saved segments.
        # A formerly grounded end may therefore become open at z = 0 with
        # its old matrix still in force. This does not apply to new wires.
        saved = self.green.model if self.green else None
        grounded_prefix = saved.n if saved and saved.ge == 1 else 0
        last = 0
        for w in self.structure.wires:
            last += w.n
            z = min(w.a[2], w.b[2])
            _require(c, z >= 0, "wire below ground", DeckError)
            _require(
                c,
                z > 0
                or self.ground == 1
                or (self.ground == 0 and (self.structure.ge == 1 or last <= grounded_prefix)),
                "unverified ground contact",
            )
            _require(c, max(w.a[2], w.b[2]) > 0, "wire in ground plane", DeckError)

    def _model(self, freq, sources) -> Model:
        if self.ground in (0, 2) and self.soil[1] < 0:
            # MAIN converts an imaginary permittivity once at matrix setup.
            self.soil = (self.soil[0], -self.soil[1] / (NEC2.soil_loss * NEC2.wavelength(freq)))
        self.finite_ground_setup |= self.ground in (0, 2)
        return replace(
            self.structure,
            sources=sources,
            f=freq,
            ground=self.ground,
            loads=self.active_loads,
            ek=self.ek,
            soil=self.soil,
            screen=self.screen,
        )

    def _save(self, c):
        """WG prepares the structure without requiring a right-hand side."""
        _require(c, not any(c.ints + c.reals), "unsupported WG fields")
        _require(c, self.freqs.count == 1, "WG requires one frequency")
        (frequency,) = self.freqs.values(self.dialect)
        self._check_ground(c)
        self.budget.reserve(c, 1)
        setup = self.stage <= _Stage.MATRIX
        if setup:
            self.active_loads = tuple(self.loads)
        model = self._model(frequency, ())
        self.available = GreenSource(model, c.line, tuple(self.comments))
        self.ordinal += 1
        event = Execution(
            job=self.job,
            ordinal=self.ordinal,
            trigger=c,
            step=1,
            model=model,
            kh=self.kh,
            kh_explicit=self.kh_explicit,
            ek_explicit=self.ek_explicit,
            frequency_header=self.stage == _Stage.FREQUENCY,
            matrix_setup=setup,
            new_solution=False,
            currents=(),
            charges=(),
            requests=(),
            networks=(),
            green=self.available,
        )
        self.group = "WG"
        if setup:
            self.stage = _Stage.SOURCES
        return event

    def _check_drive(self, c: Card, sweep: bool):
        _require(c, self.drives or self.incidents, "execution without a source", DeckError)
        if self.source_kind == 5:
            # NEC2DX gives different discontinuity drives when GF starts a
            # fresh process and when it follows WG in the same process.
            _require(c, self.green is None, "EX 5 after GF is not reproducible across restarts")
            _require(
                c,
                len(self.structure.wires) == 1
                and not self.structure.patches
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
                and not self.structure.patches
                and self.freqs.count <= 40,
                "impedance summary requires one wire feed and at most 40 frequencies",
            )
        if self.receiving_segment:
            _require(
                c,
                self.incidents
                and min(self.incident_counts) > 0
                and not sweep
                and not self.structure.patches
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
            # A single voltage feed has no segment pair to check by
            # itself. An NT or TL cancellation can return to this state.
            _require(
                c,
                (self.networks or len(self.drives) == 1) and not self.structure.patches,
                "admittance diagnostic requires a wire network or single wire feed",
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
                len(self.incidents) * self.freqs.count <= 100_000,
                "frequency and incidence count exceeds implementation limits",
            )
            if len(self.incidents) > 1:
                _require(
                    c,
                    self.near is None and self.stage <= _Stage.SOURCES,
                    "multiple incidences with retained or near observations",
                )
        self._check_ground(c)

    def _radiation(self):
        # A deferred RP sees the ground in effect at observation.
        observation = _grid(self.far, self.ground != -1, dialect=self.dialect)
        if observation.normalization or observation.directive:
            _require(self.far, not self.incidents, "directive or normalized scattering table")
        if observation.mode == 4 and self.ground == -1:
            # RDPAT still prints a zero-count screen. FFLD has no image
            # term in free space, regardless of the requested pattern mode.
            observation = replace(observation, report_screen=replace(self.last_screen, count=0))
        elif observation.mode >= 2:
            _require(self.far, self.ground != -1, "RP 2-6 requires ground")
            if observation.mode >= 4:
                _require(
                    self.far, self.screen is not None, "RP 4-6 requires a radial screen", DeckError
                )
                observation = replace(observation, report_screen=self.screen)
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
                not self.structure.patches and not self.incidents,
                "RP 1 requires voltage-driven wire geometry",
            )
            # MAIN retains ZRATI from the last finite ground setup
            # when a GN 1 card subsequently selects a perfect ground.
            _require(
                self.far,
                not (self.ground == 1 and self.finite_ground_setup),
                "RP 1 over perfect ground after a finite ground solve",
            )
        return observation

    def _observations(self, c, start, sweep):
        # An ordinary solve-only XQ goes straight to the next frequency.
        # Entering at AFTER_SOLVE on the next request also checks pending
        # near fields. A single-frequency near field returns before the RP.
        skip_fields = start <= _Stage.SOURCES and self.group == "XQ"
        self.stage = _Stage.AFTER_SOLVE if skip_fields else _Stage.AFTER_NEAR
        requests = []
        if not skip_fields:
            take_near = start != _Stage.AFTER_NEAR or c.code in ("NE", "NH")
            if take_near and self.near:
                requests.append(self.near)
                self.near = None
            if self.far and (sweep or not requests):
                requests.append(self._radiation())
                self.far = None
        return tuple(requests)

    def _commit(self, c):
        # IFLOW selects card grouping independently of the restart stage.
        # A nonzero XQ sets a cut but leaves the group open. An appended
        # EX/LD can consequently be pending while the previous solution or
        # factorization remains active. See the sequence probes.
        sweep = self.freqs.count > 1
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
            _grid(c, dialect=self.dialect)
            self.far = c
        self._check_drive(c, sweep)
        start = self.stage
        solve = start <= _Stage.SOURCES
        requests = self._observations(c, start, sweep)
        # A changed wave changes only the right-hand side. Later observations
        # retain the active wave. Reserve the whole group before its first row.
        waves = (self.incidents or (None,)) if solve else (self.active_wave,)
        group_size = len(waves) * self.freqs.count
        if solve or requests:
            self.budget.reserve(c, group_size)
        for step, freq in enumerate(self.freqs.values(self.dialect), 1):
            if solve:
                if start <= _Stage.MATRIX:
                    self.active_loads = tuple(self.loads)
                self.active_networks = tuple(self.networks)
                self.active_source_kind = self.source_kind
                self.solved = self._model(freq, tuple(self.drives))
            if not solve and not requests:
                continue
            for index, wave in enumerate(waves):
                self.active_wave = wave
                self.ordinal += 1
                yield Execution(
                    job=self.job,
                    ordinal=self.ordinal,
                    trigger=c,
                    step=step,
                    model=self.solved,
                    kh=self.kh,
                    kh_explicit=self.kh_explicit,
                    ek_explicit=self.ek_explicit,
                    frequency_header=index == 0 and start == _Stage.FREQUENCY,
                    matrix_setup=index == 0 and start <= _Stage.MATRIX,
                    new_solution=solve,
                    currents=self.currents,
                    charges=self.charges,
                    requests=requests,
                    networks=self.active_networks,
                    incident=wave,
                    coupling=self.coupling,
                    coupling_line=self.coupling_line,
                    asymmetry=self.asymmetry,
                    source_kind=self.active_source_kind,
                    impedance_reference=self.impedance_reference if sweep else None,
                    receiving_segment=self.receiving_segment,
                    group_size=group_size,
                    green=self.green,
                )
        # A completed sweep leaves the last solution active for later fields.
        if not sweep or self.impedance_reference is not None:
            self.completed_triggers.append(c.line)
        self.freqs = _Frequencies(freq)


def parse_program(
    data: bytes | str,
    *,
    dialect: str = "free",
    green: SavedGreen | None = None,
    max_actions: int | None = _DEFAULT_MAX_ACTIONS,
) -> Program:
    """Return a complete sequence or raise with source location before solving.

    max_actions bounds the number of executions retained across all jobs.
    None removes this aggregate budget. Individual card limits still apply.
    """
    if dialect not in DIALECTS:
        raise ValueError("Choose 'free' or 'fixed-bz' explicitly")
    if not isinstance(data, (bytes, str)):
        raise TypeError("deck must be bytes or str")
    source = data.encode("utf-8") if isinstance(data, str) else data
    available = None
    if green is not None:
        if not isinstance(green, SavedGreen) or green.dialect != dialect:
            raise ValueError("expected a saved Green's function matching the input dialect")
        available = GreenSource(green.model, 0, green.comments, green)
    budget = _ActionBudget(max_actions)
    job = _Job(1, budget, dialect, available)
    cards, structures, events = [], [], []
    near_replacements, completed_triggers = [], []
    for c in read_cards(source, dialect):
        if job.phase == "closed":
            raise DeckError(c, "data after EN")
        cards.append(c)
        events.extend(job.accept(c))
        if c.code == "GE":
            structures.append(job.structure)
        if c.code in ("NX", "EN"):
            near_replacements.extend(job.near_replacements)
            completed_triggers.extend(job.completed_triggers)
        if c.code == "NX":
            job = _Job(job.job + 1, budget, dialect, job.available, job.last_screen)
    if job.geometry.pending_gw is not None:
        raise DeckError(job.geometry.pending_gw, "zero-radius GW requires GC")
    if job.phase != "closed":
        raise DeckError(Card(len(cards) + 1, "EOF", ""), "missing EN")
    return Program(
        source,
        dialect,
        tuple(cards),
        tuple(events),
        tuple(near_replacements),
        tuple(completed_triggers),
        tuple(structures),
    )
