"""Project already computed results into NEC-2 report records."""

from itertools import groupby
from math import log10
from time import process_time

from .coupling import records as coupling_records
from .geometry import geometry_records
from .kernels import NEC2
from .networks import asymmetry_records
from .ngf import listing as ngf
from .pattern import field_columns, phase_deg
from .program import CONTROL, GEOMETRY
from .surfaces import patch_currents

LAYOUTS = ("nec2d", "nec1981")


def _echo(number, card):
    row = f" ***** DATA CARD NO.{number:3d}   {card.code} {card.ints[0]:3d}"
    row += "".join(f" {i:5d}" for i in card.ints[1:])
    row += "".join(f" {x:12.5E}" for x in card.reals)
    if len(row) != 128:
        raise ValueError(f"control echo overflow at line {card.line}")
    return row


def _current_row(seg, tag, center, length, current):
    xyz = "".join(f"{u:9.4f}" for u in center)
    phase = float(phase_deg(current))
    row = (
        f" {seg:5d}{tag:5d}{xyz}{length:9.5f} "
        f"{current.real:12.4E}{current.imag:12.4E}{abs(current):12.4E}{phase:9.3f}"
    )
    if len(row) != 93:
        raise ValueError("current row overflow")
    return row


def _load_row(load, layout):
    kind, tag, lo, hi, r, x, c = load
    labels = (tag, lo, hi)
    row = "".join(f"{i:{n}d}" if i else " " * n for i, n in zip(labels, (8, 5, 5), strict=True))
    if not any(labels):
        row = "    ALL".ljust(18) if layout == "nec1981" else "     ALL".ljust(18)
    slots = (r, x, c, 0, 0, 0)
    if kind == 4:
        slots = (0, 0, 0, r, x, 0)
    elif kind == 5:
        slots = (0, 0, 0, 0, 0, r)
    if layout == "nec1981":
        labels = (
            " SERIES   ",
            "PARALLEL  ",
            "SERIES (PER METER)  ",
            "PARALLEL (PER METER)",
            "FIXED IMPEDANCE     ",
            "  WIRE    ",
        )
    else:
        labels = (
            " SERIES ",
            "PARALLEL",
            " SERIES (PER METER) ",
            "PARALLEL (PER METER)",
            "FIXED IMPEDANCE ",
            "  WIRE  ",
        )

    def field(v):
        visible = abs(v) >= 1e-20 if layout == "nec1981" else abs(v) > 1e-30
        return f"{v:13.4E}" if visible else " " * 13

    row += "   " + "".join(map(field, slots)) + "   " + labels[kind]
    if len(row) != 102 + len(labels[kind]):
        raise ValueError("load row overflow")
    return row


def _blocks(layout, event):
    """Reproduce the 1981 FBLOCK partition in the report. The solve stays in memory."""
    if event.green and not event.writes_green:
        return None
    model = event.model
    n, total = model.cell_unknowns, model.unknowns
    available = 2000 if event.writes_green and event.ordinal == 1 else 4000
    if layout != "nec1981" or n * total <= available or model.n + len(model.patches) > 300:
        return None
    width = 4000 // ((2 if n == total else 1) * total)
    return _partition(n, width)


def _partition(n, width):
    count = 1 + (n - 1) // width
    return count, width, n - (count - 1) * width


def _screen(screen):
    yield " " * 40 + "RADIAL WIRE GROUND SCREEN"
    yield " " * 40 + f"{screen.count:5d} WIRES"
    yield " " * 40 + f"WIRE LENGTH={screen.length:8.2f} METERS"
    yield " " * 40 + f"WIRE RADIUS={screen.radius:10.3E} METERS"


def _terrain(grid, screen):
    yield "\n\n\n" + " " * 31 + "- - - FAR FIELD GROUND PARAMETERS - - -\n\n"
    if grid.mode >= 4:
        yield from _screen(screen)
    if grid.cliff:
        cliff = grid.cliff
        kind = "LINEAR" if grid.mode in (2, 5) else "CIRCLE"
        yield " " * 40 + f"{kind} CLIFF"
        yield " " * 40 + f"EDGE DISTANCE={cliff.distance:9.2f} METERS"
        yield " " * 40 + f"HEIGHT={cliff.height:8.2f} METERS"
        yield " " * 40 + "SECOND MEDIUM -"
        yield " " * 40 + f"RELATIVE DIELECTRIC CONST.={cliff.permittivity:7.3f}"
        yield " " * 40 + f"CONDUCTIVITY={cliff.conductivity:10.3E} MHOS"


def _matrix(result, layout, saved):
    model = result.execution.model
    sol = result if result.execution.writes_green else result.solution
    yield "\n\n\n" + " " * 31 + "- - - STRUCTURE IMPEDANCE LOADING - - -\n"
    if not model.loads and saved is not None and saved.loading:
        yield "\n" + " " * 35 + " LOADING ONLY IN N.G.F. SECTION"
    elif not model.loads:
        yield " " * 35 + "THIS STRUCTURE IS NOT LOADED"
    else:
        yield "\n       LOCATION          RESISTANCE   INDUCTANCE  CAPACITANCE       IMPEDANCE (OHMS)     CONDUCTIVITY    TYPE"
        yield "    ITAG FROM THRU          OHMS        HENRYS       FARADS        REAL      IMAGINARY    MHOS/METER"
        for load in model.loads:
            yield "\n" + _load_row(load, layout)
        if sol.multiply_loaded:
            yield "\n          NOTE, SOME OF THE ABOVE SEGMENTS HAVE BEEN LOADED TWICE - IMPEDANCES ADDED"
    yield "\n\n\n" + " " * 34 + "- - - ANTENNA ENVIRONMENT - - -\n"
    if model.ground == -1:
        yield " " * 44 + "FREE SPACE"
    elif model.ground == 1:
        yield " " * 42 + "PERFECT GROUND"
    else:
        if model.screen:
            yield from _screen(model.screen)
            yield " " * 40 + "MEDIUM UNDER SCREEN -"
        eps, sigma = model.soil
        imag = -NEC2.soil_loss * sigma * float(sol.geometry.wavelength)
        method = (
            "SOMMERFELD SOLUTION" if model.ground == 2 else "REFLECTION COEFFICIENT APPROXIMATION"
        )
        yield " " * 40 + "FINITE GROUND.  " + method
        yield " " * 40 + f"RELATIVE DIELECTRIC CONST.={eps:7.3f}"
        yield " " * 40 + f"CONDUCTIVITY={sigma:10.3E} MHOS/METER"
        yield " " * 40 + f"COMPLEX DIELECTRIC CONSTANT={eps:12.5E}{imag:12.5E}"
    if _blocks(layout, result.execution) and (model.cell_unknowns**2 > 4000 or
                                             (result.execution.writes_green and result.file.case in (3,5))):
        yield f" CP TIME TAKEN FOR FACTORIZATION = {sol.factor_seconds:12.5E}"
    yield "\n\n\n" + " " * 32 + "- - - MATRIX TIMING - - -\n"
    yield " " * 24 + f"FILL={sol.fill_seconds:9.3f} SEC.,  FACTOR={sol.factor_seconds:9.3f} SEC."


def _ports(ports, *, discontinuity=False):
    yield "   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER"
    yield "   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)"
    for port in ports:
        if port.current == 0 or port.voltage == 0:
            raise ArithmeticError(f"undefined port ratio on segment {port.segment}")
        segment = f" *{port.segment:4d}" if discontinuity else f"{port.segment:6d}"
        row = f"{port.tag:6d}{segment}"
        for x in (port.voltage, port.current, port.impedance, port.admittance):
            row += f"{x.real:12.5E}{x.imag:12.5E}"
        row += f"{port.power:12.5E}"
        if len(row) != 120:
            raise ValueError("port row overflow")
        yield row


def _networks(solution, tags):
    yield "\n\n\n" + " " * 44 + "- - - NETWORK DATA - - -"
    for kind, group in groupby(solution.networks, lambda network: network.kind):
        if kind == "TL":
            yield "\n      - FROM -    - TO -           TRANSMISSION LINE               -  -  SHUNT ADMITTANCES (MHOS)  -  -              LINE"
            yield "      TAG  SEG.   TAG  SEG.      IMPEDANCE      LENGTH            - END ONE -                 - END TWO -            TYPE"
            yield "      NO.   NO.   NO.   NO.         OHMS        METERS         REAL          IMAG.         REAL          IMAG."
        else:
            yield "\n      - FROM -    - TO -                          -  -  ADMITTANCE MATRIX ELEMENTS (MHOS)  -  -"
            yield "      TAG  SEG.   TAG  SEG.             (ONE,ONE)                   (ONE,TWO)                   (TWO,TWO)"
            yield "      NO.   NO.   NO.   NO.        REAL          IMAG.         REAL          IMAG.         REAL          IMAG."
        for card in group:
            row = " " * 4
            for i in (card.first, card.second):
                row += f"{tags[i-1]:5d} {i:5d} "
            row += "".join(f"   {v:11.4E}" for v in card.display_values)
            row += f"   {card.line_type or '':8}"
            if len(row) != 123:
                raise ValueError("network row overflow")
            yield row
    yield from asymmetry_records(solution.asymmetry)
    yield "\n\n\n" + " " * 27 + "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -\n"
    yield from _ports(solution.terminals)


def _solution(result):
    event, solved = result.execution, result.solution
    tags = event.tags
    if event.incident is not None:
        wave = event.incident
        kind = ("LINEAR", "RIGHT", "LEFT")[wave.kind - 1]
        yield "\n\n\n" + " " * 40 + "- - - EXCITATION - - -"
        row = (
            f"    PLANE WAVE    THETA={wave.theta:7.2f} DEG,  PHI={wave.phi:7.2f} DEG,  "
            f"ETA={wave.eta:7.2f} DEG,  TYPE -{kind:<6}=  AXIAL RATIO={wave.axial_ratio:6.3f}"
        )
        if len(row) != 107:
            raise ValueError("incident wave row overflow")
        yield "\n" + row
    else:
        if solved.networks:
            yield from _networks(solved, tags)
        yield "\n\n\n" + " " * 42 + "- - - ANTENNA INPUT PARAMETERS - - -\n"
        yield from _ports(solved.ports, discontinuity=event.source_kind == 5)
    g = solved.geometry
    for kind, rows, values in (
        ("current", event.currents, solved.currents),
        ("charge", event.charges, solved.charge),
    ):
        if not rows:
            continue
        if kind == "current":
            yield "\n\n\n" + " " * 29 + "- - - CURRENTS AND LOCATION - - -\n"
            yield " " * 33 + "DISTANCES IN WAVELENGTHS\n\n"
            yield "  SEG.  TAG    COORD. OF SEG. CENTER     SEG.            - - - CURRENT (AMPS) - - -"
        else:
            yield "\n\n\n" + " " * 34 + "- - - CHARGE DENSITIES - - -\n"
            yield " " * 36 + "DISTANCES IN WAVELENGTHS\n\n"
            yield "  SEG.  TAG    COORD. OF SEG. CENTER     SEG.          CHARGE DENSITY (COULOMBS/METER)"
        yield "  NO.   NO.     X        Y        Z      LENGTH     REAL        IMAG.       MAG.        PHASE"
        for absolute in rows:
            i = absolute - 1
            yield _current_row(absolute, tags[i], g.center[i], g.length[i], values[i])
    if event.model.patches:
        yield from patch_currents(event.model.patches, solved.patch_currents, g.wavelength)
    if event.incident is not None:
        return
    pin = solved.accepted
    radiated = solved.radiated
    yield "\n\n\n" + " " * 40 + "- - - POWER BUDGET - - -\n"
    for title, watts in (
        ("INPUT POWER", pin),
        ("RADIATED POWER", radiated),
        ("STRUCTURE LOSS", solved.loss),
        ("NETWORK LOSS", solved.network_loss),
    ):
        yield " " * 43 + f"{title:<14}={watts:11.4E} WATTS"
    yield " " * 43 + f"EFFICIENCY    ={100 * radiated / pin:7.2f} PERCENT"


def _pattern(obs, wavelength):
    distance = obs.grid.distance
    mag, phase, offset = field_columns(obs.values, wavelength, distance)
    yield "\n\n\n" + " " * 48 + "- - - RADIATION PATTERNS - - -" + (
        "" if distance >= 1e-20 else "\n"
    )
    if distance >= 1e-20:
        yield " " * 54 + f"RANGE={distance:13.6E} METERS"
        yield " " * 54 + f"EXP(-JKR)/R={1/distance:12.5E} AT PHASE{offset:7.2f} DEGREES\n\n"
    label = "- DIRECTIVE" if obs.grid.directive else "    - POWER"
    yield f"  - - ANGLES - -       {label} GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -"
    labels = "VERT.   HOR. " if obs.grid.vertical_horizontal else "MAJOR   MINOR"
    yield f"  THETA     PHI        {labels}   TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE "
    yield " DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES"
    gains = obs.pattern
    first, second, total = gains.first_db, gains.second_db, gains.total_db
    axial, tilt, sense = gains.axial_ratio, gains.tilt_deg, gains.sense
    for i, (theta, phi) in enumerate(obs.points):
        row = (
            f" {theta:7.2f}{phi:9.2f}   {first[i]:8.2f}{second[i]:8.2f}{total[i]:8.2f}"
            f"{axial[i]:11.5f}{tilt[i]:9.2f}  {sense[i]:6}"
            f"{mag[i,0]:15.5E}{phase[i,0]:9.2f}{mag[i,1]:15.5E}{phase[i,1]:9.2f}"
        )
        if len(row) != 120:
            raise ValueError("far-field row overflow")
        yield row
    if obs.grid.average:
        average, area = gains.average_gain, gains.solid_angle_sr / NEC2.pi
        yield f"\n\n   AVERAGE POWER GAIN={average:12.5E}       SOLID ANGLE USED IN AVERAGING=({area:7.4f})*PI STERADIANS.\n\n"

    if obs.grid.normalization:
        yield from _normalized(obs)


def _normalized(obs):
    """RDPAT fills up to three vertical groups, with shorter groups on the right."""
    labels = (" MAJOR AXIS ", " MINOR AXIS ", "   VERTICAL ", " HORIZONTAL ", "      TOTAL ")
    yield "\n\n" + " " * 37 + "- - - - NORMALIZED GAIN - - - -\n"
    yield " " * 37 + labels[obs.grid.normalization - 1] + "GAIN"
    yield " " * 38 + f"NORMALIZATION FACTOR ={obs.pattern.normalization_db:9.2f} DB\n"
    yield "    - - ANGLES - -      GAIN           - - ANGLES - -      GAIN           - - ANGLES - -      GAIN"
    yield "    THETA     PHI        DB            THETA     PHI        DB            THETA     PHI        DB"
    yield "   DEGREES  DEGREES                   DEGREES  DEGREES                   DEGREES  DEGREES"
    values = obs.pattern.normalized_db
    n, extra = divmod(len(values), 3)
    heights = [n + int(j < extra) for j in range(3)]
    for row in range(heights[0]):
        groups = []
        index = row
        for count in heights:
            if row < count:
                j, i = divmod(index, obs.grid.counts[0])
                theta = obs.grid.start[0] + i * obs.grid.step[0]
                phi = obs.grid.start[1] + j * obs.grid.step[1]
                cell = f" {theta:9.2f}{phi:9.2f} {values[index]:9.2f}"
                if len(cell) != 29:
                    raise ValueError("normalized gain row overflow")
                groups.append(cell)
            index += count
        yield "      ".join(groups)


def _ground_wave(obs):
    yield "\n\n\n" + " " * 29 + "- - - RADIATED FIELDS NEAR GROUND - - -\n"
    yield "        - - - LOCATION - - -          - - E(THETA) - -        - - E(PHI) - -        - - E(RADIAL) - -"
    yield "       RHO      PHI         Z            MAG      PHASE         MAG      PHASE         MAG      PHASE"
    yield "     METERS   DEGREES    METERS        VOLTS/M   DEGREES      VOLTS/M   DEGREES      VOLTS/M   DEGREES\n"
    for (rho, phi, z), values in zip(obs.points, obs.values, strict=True):
        row = f"   {rho:9.2f}  {phi:7.2f}  {z:9.2f} "
        row += "".join(f"   {abs(v):11.4E}  {float(phase_deg(v)):7.2f}" for v in values)
        if len(row) != 102:
            raise ValueError("ground-wave row overflow")
        yield row


def _near(obs):
    name, prefix, units = (
        ("ELECTRIC", "E", "VOLTS/M") if obs.grid.kind == "NE" else ("MAGNETIC", "H", " AMPS/M")
    )
    yield "\n\n\n" + " " * 35 + f"- - - NEAR {name} FIELDS - - -\n"
    yield " " * 12 + "-  LOCATION  -" + " " * 21 + (" " * 15).join(
        f"-  {prefix}{a}  -" for a in "XYZ"
    )
    yield "        X          Y          Z          MAGNITUDE   PHASE      MAGNITUDE   PHASE      MAGNITUDE   PHASE"
    yield "      METERS     METERS     METERS        " + "      ".join([units + "   DEGREES"] * 3)
    for point, values in zip(obs.points, obs.values, strict=True):
        row = "  " + "".join(f"  {x:9.4f}" for x in point) + " "
        row += "".join(f"   {abs(v):11.4E}  {float(phase_deg(v)):7.2f}" for v in values)
        if len(row) != 105:
            raise ValueError("near-field row overflow")
        yield row


def _impedance(sweep):
    yield "\n\n\n" + " " * 36 + "- - - INPUT IMPEDANCE DATA - - -"
    yield " " * 45 + f"SOURCE SEGMENT NO.{sweep.segment:4d}"
    yield " " * 45 + f"NORMALIZATION FACTOR={sweep.reference_ohm:12.5E}\n"
    yield "       FREQ.             -  -  UNNORMALIZED IMPEDANCE  -  -                     -  -  NORMALIZED IMPEDANCE  -  -"
    yield "                   RESISTANCE    REACTANCE      MAGNITUDE    PHASE       RESISTANCE    REACTANCE      MAGNITUDE    PHASE"
    yield "        MHZ           OHMS          OHMS           OHMS     DEGREES                                               DEGREES\n"
    for mhz, z, normalized in zip(
        sweep.frequencies_mhz, sweep.impedances, sweep.normalized, strict=True
    ):
        row = f"   {mhz:9.3f}"
        phase = float(phase_deg(z))
        for value in (z, normalized):
            row += f"    {value.real:12.5E}  {value.imag:12.5E}   {abs(value):12.5E}  {phase:7.2f}"
        if len(row) != 120:
            raise ValueError("impedance summary row overflow")
        yield row


def _receiving(data):
    wave = data.waves[0]
    kind = ("LINEAR", "RIGHT", "LEFT")[wave.kind - 1]
    parameters = (
        f"ETA={wave.eta:7.2f} DEGREES",
        f"TYPE -{kind:<6}",
        f"AXIAL RATIO={wave.axial_ratio:6.3f}",
    )
    yield "\n\n\n" + " " * 33 + "- - - RECEIVING PATTERN PARAMETERS - - -"
    for label in parameters:
        yield " " * 43 + label
    yield "\n           THETA      PHI          -  CURRENT  -         SEG"
    yield "           (DEG)     (DEG)       MAGNITUDE    PHASE      NO.\n"
    for wave, i in zip(data.waves, data.currents, strict=True):
        row = (
            " " * 10
            + f"{wave.theta:7.2f}   {wave.phi:7.2f}    {abs(i):11.4E}   {float(phase_deg(i)):7.2f}    {data.segment:5d}"
        )
        if len(row) != 61:
            raise ValueError("receiving current row overflow")
        yield row
    yield "\n\n\n" + " " * 32 + "- - - NORMALIZED RECEIVING PATTERN - - -"
    yield " " * 41 + f"NORMALIZATION FACTOR={data.reference_a:11.4E}"
    for label in parameters:
        yield " " * 41 + label
    yield " " * 41 + f"SEGMENT NO.={data.segment:5d}\n"
    yield "                     THETA      PHI         -  PATTERN  -"
    yield "                     (DEG)     (DEG)        DB        MAGNITUDE\n"
    for wave, value in zip(data.waves, data.normalized, strict=True):
        db = 20 * log10(value) if value >= 1e-20 else -999.99
        row = " " * 20 + f"{wave.theta:7.2f}   {wave.phi:7.2f}    {db:7.2f}    {value:11.4E}"
        if len(row) != 63:
            raise ValueError("receiving pattern row overflow")
        yield row


def _sections(result, layout, saved):
    event = result.execution
    sol = result if event.writes_green else result.solution
    if event.ordinal == 1 and (blocks := _blocks(layout, event)):
        count, width, last = blocks
        yield f"\n\n MATRIX FILE STORAGE -  NO. BLOCKS={count:5d} COLUMNS PER BLOCK={width:5d} COLUMNS IN LAST BLOCK={last:5d}"
        rows = event.model.cell_unknowns
        if rows != event.model.unknowns:
            if rows * rows <= 4000:
                yield " SUBMATRICIES FIT IN CORE"
            else:
                count, width, last = _partition(rows, 4000 // (2 * rows))
                yield f" SUBMATRIX PARTITIONING -  NO. BLOCKS={count:5d} COLUMNS PER BLOCK={width:5d} COLUMNS IN LAST BLOCK={last:5d}"
    if event.frequency_header:
        yield "\n\n\n\n" + " " * 33 + "- - - - - - FREQUENCY - - - - - -\n"
        yield " " * 36 + f"FREQUENCY={event.model.f:11.4E} MHZ"
        yield " " * 36 + f"WAVELENGTH={float(sol.geometry.wavelength):11.4E} METERS"
        yield "\n\n\n\n" + " " * 20 + f"APPROXIMATE INTEGRATION EMPLOYED FOR SEGMENTS MORE THAN{event.kh:8.3f} WAVELENGTHS APART"
        if event.model.ek:
            yield "\n" + " " * 20 + "THE EXTENDED THIN WIRE KERNEL WILL BE USED"
    if event.matrix_setup:
        yield from _matrix(result, layout, saved)
    if event.writes_green:
        yield from ngf.storage(result.file)
        return
    if event.receiving_segment:
        if result.receiving:
            yield from _receiving(result.receiving)
        return
    if event.new_solution:
        yield from _solution(result)
        yield from coupling_records(result.coupling)
    for obs in result.observations:
        if obs.grid.kind == "RP" and obs.grid.mode == 1:
            yield from _ground_wave(obs)
        elif obs.grid.kind == "RP":
            if obs.grid.mode >= 2:
                yield from _terrain(obs.grid, result.execution.model.screen)
            yield from _pattern(obs, float(sol.geometry.wavelength))
        else:
            yield from _near(obs)
    if result.impedance_sweep:
        yield from _impedance(result.impedance_sweep)


def records(program, results, layout, elapsed=0.0):
    """Preserve card echoes, including controls that do not produce a solution."""
    if layout not in LAYOUTS:
        raise ValueError("Unknown listing layout")
    # Part II MA72 and MA789 read 13 A6 words after the two-column label.
    # The later ports use 19 A4 words. Preserve trailing columns and spaces.
    comment_width = 78 if layout == "nec1981" else 76
    started = process_time()
    results = tuple(results)
    groups = groupby(results, lambda result: result.execution.trigger.line)
    line, group = next(groups, (None, None))
    first = True
    jobs = {r.execution.job: r for r in reversed(results)}
    files = {r.execution.trigger.line:r.file for r in results if r.execution.writes_green}
    job = 0
    for c in program.cards:
        if first:
            job += 1
            geometry = []
            initial = jobs[job].execution
            saved = None
            border = " " * 33 + "*" * (45 if layout == "nec2d" else 36)
            yield "1\n\n\n\n" + border
            banner = (
                "NEC-Neo, 1981 storage layout emulated" if _blocks(layout, initial) else "NEC-Neo"
            )
            yield "\n" + " " * 36 + f"NUMERICAL ELECTROMAGNETICS CODE ({banner})"
            yield "\n" + border
            yield "\n\n\n\n" + " " * 37 + "- - - - COMMENTS - - - -\n\n"
            first, count = False, 0
        if c.code in ("CM", "CE"):
            yield " " * 25 + c.raw[2 : 2 + comment_width].ljust(comment_width)
        if c.code in GEOMETRY and c.code != "GE":
            geometry.append(c)
        if c.code == "GF":
            saved = initial.green.external or files[initial.green.line]
            yield from ngf.header(saved, layout, c.ints[0])
        if c.code == "GE":
            yield from geometry_records(initial.model, geometry, c.ints[0], layout,
               saved_count=saved.model.n if saved else 0,
               extension=ngf.extension(saved,jobs[job].added_unknowns,layout) if saved else ())
        if c.code in CONTROL:
            count += 1
            yield _echo(count, c)
        if c.line in program.near_replacements:
            yield "\n\n\n          WHEN MULTIPLE FREQUENCIES ARE REQUESTED, ONLY ONE NEAR FIELD CARD CAN BE USED -"
            yield "          LAST CARD READ IS USED"
        if c.line == line:
            for result in group:
                yield from _sections(result, layout, saved)
            line, group = next(groups, (None, None))
        if c.line in program.completed_triggers:
            yield "\n" * 5
        if c.code == "NX":
            first = True
    if line is not None:
        raise AssertionError("unconsumed execution")
    elapsed += process_time() - started
    yield f"\n RUN TIME ={elapsed:10.3f}"
