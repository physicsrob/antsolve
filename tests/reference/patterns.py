"""Read normalized gain and near-ground rows independently of the writer."""

import re

from . import reports

_WAVE_LABELS = (
    "",
    "- - - LOCATION - - - - - E(THETA) - - - - E(PHI) - - - - E(RADIAL) - -",
    "RHO PHI Z MAG PHASE MAG PHASE MAG PHASE",
    "METERS DEGREES METERS VOLTS/M DEGREES VOLTS/M DEGREES VOLTS/M DEGREES",
    "",
)
# RDPAT format 43 contains mandatory blanks even when adjacent fields fill.
_START = (3, 14, 23, 36, 49, 59, 72, 82, 95)
_END = (12, 21, 32, 47, 56, 70, 79, 93, 102)
_WAVE_FIXED = re.compile(r" *-?\d+\.\d{2}")
_MAG = re.compile(r" *\d\.\d{4}E[+-]\d\d")


def _columns(line):
    if len(line) != _END[-1]:
        raise ValueError("bad ground-wave row width")
    previous = 0
    fields = []
    for start, end in zip(_START, _END, strict=True):
        if line[previous:start].strip():
            raise ValueError("missing ground-wave column separator")
        fields.append(line[start:end])
        previous = end
    return fields


def ground_wave(lines, i, title, layout, identity):
    if title != "RADIATED FIELDS NEAR GROUND":
        return None
    if identity[2] != "RP" or identity[3] is None:
        raise ValueError("ground wave without an active RP frequency")
    labels = tuple(lines[i : i + len(_WAVE_LABELS)])
    if tuple(" ".join(line.split()) for line in labels) != _WAVE_LABELS:
        raise ValueError("invalid ground-wave columns or units")
    i += len(labels)
    rows = []
    while i < len(lines) and lines[i].strip():
        # A frequency sweep can end immediately before the next control echo.
        if reports.ECHO.fullmatch(lines[i]):
            break
        row = tuple(map(reports._value, _columns(lines[i])))
        if min(row[3::2]) < 0:
            raise ValueError("negative ground-wave magnitude")
        rows.append(row)
        layout[i] = ("ground_wave", len(lines[i]))
        i += 1
    if not rows:
        raise ValueError("missing ground-wave rows")
    return (reports.Table(*identity, "ground_wave", _END[-1], tuple(rows), labels),), i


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


def normalized(lines, i, title, layout, identity):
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
