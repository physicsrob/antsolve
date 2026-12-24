"""Candidate wire listings for the 1981, NEC-2D and Sun-4 output profiles."""

from itertools import groupby
from time import process_time

import numpy as np

from experiments.reference.deck import legacy_port
from experiments.reference.listing import current_row, polarizations
from experiments.tensor.wire import K, ETA
from .backend import execute
from .geometry import geometry_records
from .program import CONTROL, parse_program

LAYOUTS = ("nec2d", "nec81", "nec1981")


def _echo(number, card):
    row = f" ***** DATA CARD NO.{number:3d}   {card.code} {card.ints[0]:3d}"
    row += "".join(f" {i:5d}" for i in card.ints[1:])
    row += "".join(f" {x:12.5E}" for x in card.reals)
    if len(row) != 128:
        raise ValueError(f"control echo overflow at line {card.line}")
    return row


def _zero_scale(value):
    """Four significant digits, as in a Fortran 0P,Ew.4 field."""
    if value == 0:
        return "0.0000E+00"
    mantissa, exponent = f"{abs(value):.3E}".split("E")
    sign = "-" if value < 0 else ""
    return sign + "0." + mantissa.replace(".", "") + f"E{int(exponent)+1:+03d}"


def _load_row(load, layout):
    kind, tag, lo, hi, resistance, inductance, capacitance = load
    labels = (tag, lo, hi)
    row = "".join(f"{x:{n}d}" if x else " " * n for x, n in zip(labels, (8, 5, 5), strict=True))
    if not any(labels):
        row = "     ALL" + " " * 10
    slots = (
        (resistance, inductance, capacitance, 0, 0, 0) if kind == 0 else (0, 0, 0, 0, 0, resistance)
    )

    def field(v):
        if abs(v) <= 1e-30:
            return " " * 13
        return _zero_scale(v).rjust(13) if layout == "nec81" else f"{v:13.4E}"

    row += "   " + "".join(map(field, slots))
    # PRNT pads these labels to ten columns in the printed program and eight in the ports.
    label_width = 10 if layout == "nec1981" else 8
    label = " SERIES" if kind == 0 else "  WIRE"
    row += "   " + label.ljust(label_width)
    if len(row) != 102 + label_width:
        raise ValueError("load row overflow")
    return row


def _matrix(result, layout):
    model = result.execution.model
    sol = result.solution
    yield "\n\n\n" + " " * 31 + "- - - STRUCTURE IMPEDANCE LOADING - - -\n"
    if not model.loads:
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
        eps, sigma = model.soil
        # Report the actual value used in SegmentOperator.reflection.
        imag = -ETA / K * sigma * float(sol.geometry.wavelength)
        yield " " * 40 + "FINITE GROUND.  REFLECTION COEFFICIENT APPROXIMATION"
        yield " " * 40 + f"RELATIVE DIELECTRIC CONST.={eps:7.3f}"
        yield " " * 40 + f"CONDUCTIVITY={sigma:10.3E} MHOS/METER"
        yield " " * 40 + f"COMPLEX DIELECTRIC CONSTANT={eps:12.5E}{imag:12.5E}"
    unit, scale = ("MIN", 60) if layout == "nec81" else ("SEC", 1)
    yield "\n\n\n" + " " * 32 + "- - - MATRIX TIMING - - -\n"
    # The study uses a combined factorization and backsolve.
    yield " " * 24 + f"FILL={sol.fill_seconds/scale:9.3f} {unit}.,  FACTOR={sol.solve_seconds/scale:9.3f} {unit}."


def _solution(result):
    event, solved = result.execution, result.solution
    yield "\n\n\n" + " " * 42 + "- - - ANTENNA INPUT PARAMETERS - - -\n"
    yield "   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER"
    yield "   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)"
    for (tag, absolute), (_, _, voltage) in zip(event.feeds, event.model.sources, strict=True):
        yield legacy_port(tag, absolute, voltage, solved.currents[absolute - 1])
    tags = event.tags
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
            yield current_row(
                absolute, tags[i], g.center[i], g.length[i], values[i], leading_zero=True
            )
    pin = solved.accepted
    radiated = pin - solved.loss
    yield "\n\n\n" + " " * 40 + "- - - POWER BUDGET - - -\n"
    for title, watts in (
        ("INPUT POWER", pin),
        ("RADIATED POWER", radiated),
        ("STRUCTURE LOSS", solved.loss),
        ("NETWORK LOSS", 0.0),
    ):
        yield " " * 43 + f"{title:<14}={watts:11.4E} WATTS"
    yield " " * 43 + f"EFFICIENCY    ={100 * radiated / pin:7.2f} PERCENT"


def _average(obs, gain):
    """RDPAT average of the existing power gain samples over the requested angles."""
    grid = obs.grid
    n, m = grid.counts
    dt, dp = np.deg2rad(grid.step)
    start = np.deg2rad(grid.start[0])
    stop = start + (n - 1) * dt
    extent = abs(dp * (m - 1) * (np.cos(start) - np.cos(stop)))
    if extent < 1e-15:
        raise ValueError("undefined average for a zero-area pattern")
    # Integrate each angular bin to its half-step edges. Both end planes
    # and the first and last theta intervals have half their usual width.
    # Ground can suppress rows. Keep the *specified* solid angle in the divisor.
    theta, phi = np.deg2rad(obs.points).T
    it = np.rint((theta - start) / dt)
    ip = np.rint((phi - np.deg2rad(grid.start[1])) / dp)
    lower = np.where(it == 0, theta, theta - dt / 2)
    upper = np.where(it == n - 1, theta, theta + dt / 2)
    weights = abs(dp * (np.cos(lower) - np.cos(upper))) * np.where(
        (ip == 0) | (ip == m - 1), 0.5, 1
    )
    return (weights @ gain) / extent, extent / np.pi


def _pattern(obs, power, wavelength):
    distance = obs.grid.distance
    yield "\n\n\n" + " " * 48 + "- - - RADIATION PATTERNS - - -" + (
        "" if distance >= 1e-20 else "\n"
    )
    if distance >= 1e-20:
        offset = -360 * ((distance / wavelength) % 1)
        yield " " * 54 + f"RANGE={distance:13.6E} METERS"
        yield " " * 54 + f"EXP(-JKR)/R={1/distance:12.5E} AT PHASE{offset:7.2f} DEGREES\n\n"
    yield "  - - ANGLES - -           - POWER GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -"
    labels = "VERT.   HOR. " if obs.grid.vertical_horizontal else "MAJOR   MINOR"
    yield f"  THETA     PHI        {labels}   TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE "
    yield " DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES"
    et, ep = obs.values.T
    first, second, total, axial, tilt, sense = polarizations(et, ep, power)
    mag, phase = abs(obs.values), np.angle(obs.values, deg=True)
    linear = K / (ETA * power) * mag**2
    if obs.grid.vertical_horizontal:
        first, second = np.where(
            linear >= 1e-20, 10 * np.log10(np.maximum(linear, 1e-300)), -999.99
        ).T
    if distance >= 1e-20:
        mag /= distance
        phase += offset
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
        average, area = _average(obs, linear.sum(axis=1))
        yield f"\n\n   AVERAGE POWER GAIN={average:12.5E}       SOLID ANGLE USED IN AVERAGING=({area:7.4f})*PI STERADIANS.\n\n"


def _peak_column(values):
    # NEC-81 prints the peak of the real three-component field over one
    # cycle. This is a projection of the existing phasors for the listing.
    peak = np.sqrt((np.vdot(values, values).real + abs(np.dot(values, values))) / 2)
    return _zero_scale(peak).rjust(17)


def _near(obs, layout):
    extra = layout == "nec81"
    name, prefix, units = (
        ("ELECTRIC", "E", "VOLTS/M") if obs.grid.kind == "NE" else ("MAGNETIC", "H", " AMPS/M")
    )
    yield "\n\n\n" + " " * 35 + f"- - - NEAR {name} FIELDS - - -\n"
    yield " " * 12 + "-  LOCATION  -" + " " * 21 + (" " * 15).join(
        f"-  {prefix}{a}  -" for a in "XYZ"
    ) + ("          - PEAK FIELDS -" if extra else "")
    yield "        X          Y          Z          MAGNITUDE   PHASE      MAGNITUDE   PHASE      MAGNITUDE   PHASE" + (
        "         MAGNITUDE" if extra else ""
    )
    yield "      METERS     METERS     METERS        " + "      ".join(
        [units + "   DEGREES"] * 3
    ) + ("         " + units.strip() if extra else "")
    for point, values in zip(obs.points, obs.values, strict=True):
        row = "  " + "".join(f"  {x:9.4f}" for x in point) + " "
        row += "".join(f"   {abs(v):11.4E}  {np.angle(v, deg=True):7.2f}" for v in values)
        if extra:
            row += _peak_column(values)
        if len(row) != (122 if extra else 105):
            raise ValueError("near-field row overflow")
        yield row


def _sections(result, layout):
    event, sol = result.execution, result.solution
    if event.frequency_header:
        yield "\n\n\n\n" + " " * 33 + "- - - - - - FREQUENCY - - - - - -\n"
        yield " " * 36 + f"FREQUENCY={event.model.f:11.4E} MHZ"
        yield " " * 36 + f"WAVELENGTH={float(sol.geometry.wavelength):11.4E} METERS"
        yield "\n\n\n\n" + " " * 20 + f"APPROXIMATE INTEGRATION EMPLOYED FOR SEGMENTS MORE THAN{event.kh:8.3f} WAVELENGTHS APART"
        if event.model.ek:
            yield "\n" + " " * 20 + "THE EXTENDED THIN WIRE KERNEL WILL BE USED"
    if event.matrix_setup:
        yield from _matrix(result, layout)
    if event.new_solution:
        yield from _solution(result)
    for obs in result.observations:
        if obs.grid.kind == "RP":
            yield from _pattern(obs, sol.accepted, float(sol.geometry.wavelength))
        else:
            yield from _near(obs, layout)


def archived_listing(text):
    """Restore the exact pre-rename job title for historical report hashes."""
    heading = "\n" + " " * 36 + "NUMERICAL ELECTROMAGNETICS CODE"
    return text.replace(heading + " (Antsolve)\n", heading + " (NEC-Neo)\n")


def records(program, backend="torch", layout="nec2d"):
    """Preserve card echoes, including controls that do not produce a solution."""
    if layout not in LAYOUTS:
        raise ValueError("Unknown listing layout")
    # Part II MA72 and MA789 read 13 A6 words after the two-column label.
    # The later ports use 19 A4 words. Preserve trailing columns and spaces.
    comment_width = 78 if layout == "nec1981" else 76
    started = process_time()
    groups = groupby(execute(program, backend), lambda result: result.execution.trigger.line)
    line, group = next(groups, (None, None))
    first = True
    jobs = {e.job: e.model for e in reversed(program.executions)}
    job = 0
    for c in program.cards:
        if first:
            job += 1
            geometry = []
            border = " " * 33 + "*" * (45 if layout == "nec2d" else 36)
            yield "1\n\n\n\n" + border
            yield "\n" + " " * 36 + "NUMERICAL ELECTROMAGNETICS CODE (Antsolve)"
            yield "\n" + border
            yield "\n\n\n\n" + " " * 37 + "- - - - COMMENTS - - - -\n\n"
            first, count = False, 0
        if c.code in ("CM", "CE"):
            yield " " * 25 + c.raw[2 : 2 + comment_width].ljust(comment_width)
        if c.code in ("GW", "GS"):
            geometry.append(c)
        if c.code == "GE":
            yield from geometry_records(jobs[job], geometry, c.ints[0], layout)
        if c.code in CONTROL:
            count += 1
            yield _echo(count, c)
        if c.line in program.near_replacements:
            yield "\n\n\n          WHEN MULTIPLE FREQUENCIES ARE REQUESTED, ONLY ONE NEAR FIELD CARD CAN BE USED -"
            yield "          LAST CARD READ IS USED"
        if c.line == line:
            for result in group:
                yield from _sections(result, layout)
            line, group = next(groups, (None, None))
        if c.line in program.completed_triggers:
            yield "\n" * 5
        if c.code == "NX":
            first = True
    if line is not None:
        raise AssertionError("unconsumed execution")
    elapsed = (process_time() - started) / (60 if layout == "nec81" else 1)
    yield f"\n RUN TIME ={elapsed:10.3f}"


def render(data, dialect, backend="torch", layout="nec2d"):
    program = parse_program(data, dialect)
    return "\n".join(records(program, backend, layout)) + "\n"
