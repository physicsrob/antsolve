"""Read RDPAT normalization factors and column-major gain grids independently."""

from collections import defaultdict
import re

from . import reports

_GAIN = ("MAJOR AXIS GAIN", "MINOR AXIS GAIN", "VERTICAL GAIN", "HORIZONTAL GAIN", "TOTAL GAIN")
_FACTOR = re.compile(r" {38}NORMALIZATION FACTOR =(.{9}) DB")
_FIXED = re.compile(r" *-?\d+\.\d{2}")
_LABELS = ("",) + tuple(
    " ".join([s] * 3) for s in ("- - ANGLES - - GAIN", "THETA PHI DB", "DEGREES DEGREES")
)
_KINDS = ("normalization", "normalized")


def _fields(line):
    """Unpack the one, two or three printed 29-column groups of FORMAT 46."""
    if len(line) not in (29, 64, 99):
        raise ValueError("bad normalized gain row width")
    for start in range(0, len(line), 35):
        group = line[start : start + 29]
        if group[0] != " " or group[19] != " " or line[start + 29 : start + 35].strip():
            raise ValueError("missing normalized gain column separator")
        yield group[1:10], group[10:19], group[20:29]


def formats_match(kind, line):
    """Check F9.2 precision separately from decoded values."""
    if kind == "normalization":
        match = _FACTOR.fullmatch(line)
        return bool(match and _FIXED.fullmatch(match[1]))
    if kind != "normalized":
        raise ValueError("expected a normalized gain table")
    try:
        return all(_FIXED.fullmatch(field) for group in _fields(line) for field in group)
    except ValueError:
        return False


def _section(lines, i, title, layout, identity):
    if title != "NORMALIZED GAIN":
        return None
    if identity[2] != "RP" or identity[3] is None:
        raise ValueError("normalized gain without an active RP frequency")
    header = tuple(lines[i : i + 7])
    if len(header) != 7 or header[0] or header[1].strip() not in _GAIN:
        raise ValueError("bad normalized gain title")
    mode = _GAIN.index(header[1].strip()) + 1
    match = _FACTOR.fullmatch(header[2])
    if not match or tuple(" ".join(s.split()) for s in header[3:]) != _LABELS:
        raise ValueError("bad normalized gain factor, columns or units")
    layout[i + 2] = ("normalization", 72)
    scaling = reports.Table(
        *identity, "normalization", 72, ((mode, reports._value(match[1])),), header[:2]
    )
    i += len(header)
    columns = ([], [], [])
    partial = False
    while i < len(lines) and lines[i].strip() and not reports.ECHO.fullmatch(lines[i]):
        if partial:
            raise ValueError("normalized gain row after partial final row")
        line = lines[i]
        for j, fields in enumerate(_fields(line)):
            columns[j].append(tuple(map(reports._value, fields)))
        layout[i] = ("normalized", len(line))
        partial = len(line) != 99
        i += 1
    if not columns[0]:
        raise ValueError("missing normalized gain rows")
    rows = tuple(sample for column in columns for sample in column)
    gains = reports.Table(*identity, "normalized", 29, rows, header[3:])
    return (scaling, gains), i


def _check_pattern(table, axes, directive):
    gain = "DIRECTIVE" if directive else "POWER"
    components = "VERT. HOR." if axes else "MAJOR MINOR"
    labels = (
        f"- - ANGLES - - - {gain} GAINS - - - - POLARIZATION - - - - - - E(THETA) - - - - - - E(PHI) - - -",
        f"THETA PHI {components} TOTAL AXIAL TILT SENSE MAGNITUDE PHASE MAGNITUDE PHASE",
        "DEGREES DEGREES DB DB DB RATIO DEG. VOLTS/M DEGREES VOLTS/M DEGREES",
    )
    if tuple(" ".join(s.split()) for s in table.labels) != labels:
        raise ValueError("RP gain heading or components differ from the request")


def _grid(rp, scaling, normalized, nt, nphi, mode, values, average_only):
    ((component, factor),) = scaling.rows
    if component != mode:
        raise ValueError("normalization component differs from RP")
    theta, phi, dt, dp, _, specified = values
    if abs(specified) > 1e-20 and abs(factor - specified) > 0.005 + 1e-10:
        raise ValueError("normalization factor differs from RP")
    ordinary_count = 0 if average_only else nt * nphi
    if min(nt, nphi) < 1 or len(rp.rows) != ordinary_count or len(normalized.rows) != nt * nphi:
        raise ValueError("incomplete normalized grid or unsupported horizon clipping")
    for grid in (rp.rows, normalized.rows):
        for index, row in enumerate(grid):
            angles = theta + (index % nt) * dt, phi + (index // nt) * dp
            if any(abs(x - y) > 0.005 + 1e-10 for x, y in zip(row[:2], angles, strict=True)):
                raise ValueError("wrong normalized RP angles or order")


def validate(report):
    """Bind each normalized section to its RP grid and optional average."""
    requests = {}
    count = 1
    for job, number, code, ints, values in report.controls:
        if code == "FR":
            count = ints[1] or 1
        if code == "RP" and ints[0] in (0, 2, 3, 4, 5, 6):
            option = ints[3]
            axes, mode, directive, average = (option // place % 10 for place in (1000, 100, 10, 1))
            if mode or directive or average == 2:
                if not 0 <= option <= 1512 or mode > 5 or directive > 1 or average > 2:
                    raise ValueError("unsupported normalized RP option")
                nt, nphi = ints[1] or 1, ints[2] or 1
                avg = average if nt > 1 and nphi > 1 else 0
                requests[job, number] = count, nt, nphi, axes, mode, directive, avg, values
        if code in ("RP", "XQ", "NX"):
            count = 1
    if not requests and not any(t.kind in _KINDS for t in report.tables):
        return report
    # A blank line ends a physical table. Catch records stranded after it,
    # which would otherwise survive as literal layout instead of data.
    for line in report.layout:
        if isinstance(line, str) and (
            _FACTOR.fullmatch(line)
            or (len(line) in (29, 64, 99) and formats_match("normalized", line))
        ):
            raise ValueError("orphan normalization factor or normalized gain row")
    groups = defaultdict(list)
    for table in report.tables:
        key = table.job, table.card_number
        if key in requests:
            groups[key].append(table)
        elif table.kind in _KINDS:
            raise ValueError("normalized gain without matching RP")
    for key, request in requests.items():
        count, nt, nphi, axes, mode, directive, avg, values = request
        stages = ("RP",) + (("average",) if avg else ()) + (_KINDS if mode else ())
        tables = groups[key]
        headers = seen = 0
        for i, table in enumerate(tables):
            if table.kind == "frequency":
                headers += 1
            if table.kind == "RP":
                if count > 1 and headers != seen + 1:
                    raise ValueError("incomplete normalized RP frequency sweep")
                _check_pattern(table, axes, directive)
                block = tables[i : i + len(stages)]
                if tuple(t.kind for t in block) != stages or any(
                    t.identity[:-1] != table.identity[:-1] for t in block
                ):
                    raise ValueError("missing or out-of-order RP average or normalization")
                if mode:
                    _grid(table, block[-2], block[-1], nt, nphi, mode, values, avg == 2)
                seen += 1
        records = sum(t.kind in ("RP", "average", *_KINDS) for t in tables)
        if seen != count or headers > count or records != count * len(stages):
            raise ValueError("missing or extra normalized RP sections")
    return report
