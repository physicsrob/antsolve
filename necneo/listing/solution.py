"""Feed, circuit, coupling, current and power sections."""

from itertools import groupby
from math import log10

from ..networks import Asymmetry
from ..pattern import phase_deg
from .geometry import patch_currents


def asymmetry_records(asymmetry: Asymmetry | None):
    """Emit NETWK format 58 before factorization and the connection-point heading."""
    if asymmetry is None:
        return
    first = (
        "   MAXIMUM RELATIVE ASYMMETRY OF THE DRIVING POINT ADMITTANCE MATRIX IS"
        f"{asymmetry.maximum:10.3E} FOR SEGMENTS{asymmetry.first:5d} AND{asymmetry.second:5d}"
    )
    second = f"   RMS RELATIVE ASYMMETRY IS{asymmetry.rms:10.3E}"
    if len(first) != 108 or len(second) != 38:
        raise ValueError("Asymmetry diagnostic row overflow")
    yield "\n\n\n" + first
    yield second


def coupling_records(coupling):
    """Project a completed calculation after POWER BUDGET in either layout."""
    if not coupling:
        return
    yield "\n\n\n" + " " * 36 + "- - - ISOLATION DATA - - -\n"
    yield "      - - COUPLING BETWEEN - -        MAXIMUM               - - - FOR MAXIMUM COUPLING - - -"
    yield "            SEG.              SEG.   COUPLING    LOAD IMPEDANCE (2ND SEG.)       INPUT IMPEDANCE"
    yield "  TAG/SEG.   NO.    TAG/SEG.   NO.      (DB)        REAL         IMAG.         REAL         IMAG."
    for pair in coupling:
        row = "".join(
            f" {tag:4d} {ordinal:4d} {segment:5d}  "
            for tag, ordinal, segment in (pair.first, pair.second)
        )
        row += f"{pair.db:9.3f}  "
        for z in (pair.load_impedance, pair.input_impedance):
            row += f"  {z.real:12.5E} {z.imag:12.5E}"
        if len(row) != 101:
            raise ValueError("CP isolation row overflow")
        yield row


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
    for step, squared in solution.network_pivots:
        yield f" PIVOT({step:3d})={squared:16.8E}"
    yield "\n\n\n" + " " * 27 + "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -\n"
    yield from _ports(solution.terminals)


def records(result):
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


def impedance(sweep):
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


def receiving(data):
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
