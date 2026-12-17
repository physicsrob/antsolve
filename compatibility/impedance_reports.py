"""Independently read the EX 0 / EX 5 input impedance sweep in MAIN."""

from collections import defaultdict
import math
import re

from . import reports

_KINDS = ("impedance_reference", "impedance")
_SOURCE = re.compile(r" {45}SOURCE SEGMENT NO\.(.{4})")
_FACTOR = re.compile(r" {45}NORMALIZATION FACTOR=( \d\.\d{5}E[+-]\d\d)")
_LABELS = (
    "",
    "FREQ. - - UNNORMALIZED IMPEDANCE - - - - NORMALIZED IMPEDANCE - -",
    "RESISTANCE REACTANCE MAGNITUDE PHASE RESISTANCE REACTANCE MAGNITUDE PHASE",
    "MHZ OHMS OHMS OHMS DEGREES DEGREES",
    "",
)
# FORMAT 186 has literal blanks between the numeric columns.
_START = (3, 16, 30, 45, 59, 70, 84, 99, 113)
_END = (12, 28, 42, 57, 66, 82, 96, 111, 120)
_MHZ = re.compile(r" *\d+\.\d{3}")
_SCI = re.compile(r"[ -]\d\.\d{5}E[+-]\d\d")
_DEG = re.compile(r" *-?\d+\.\d{2}")
_COLUMNS = (_MHZ, _SCI, _SCI, _SCI, _DEG, _SCI, _SCI, _SCI, _DEG)


def _columns(line):
    if len(line) != _END[-1]:
        raise ValueError("bad input impedance row width")
    previous = 0
    for start, end, pattern in zip(_START, _END, _COLUMNS, strict=True):
        if line[previous:start].strip() or not pattern.fullmatch(line[start:end]):
            raise ValueError("bad input impedance column separator or precision")
        yield line[start:end]
        previous = end


def formats_match(kind, line):
    if kind == "impedance_reference":
        return bool(_FACTOR.fullmatch(line))
    if kind != "impedance":
        raise ValueError("expected an impedance table")
    try:
        tuple(_columns(line))
    except ValueError:
        return False
    return True


def _section(lines, i, title, layout, identity):
    if title != "INPUT IMPEDANCE DATA":
        return None
    if identity[2] not in ("RP", "XQ") or identity[3] is None:
        raise ValueError("impedance summary without an active sweep")
    source = _SOURCE.fullmatch(lines[i]) if i < len(lines) else None
    factor = _FACTOR.fullmatch(lines[i + 1]) if i + 1 < len(lines) else None
    if not source or not factor:
        raise ValueError("bad impedance source or normalization line")
    segment, scale = reports._integer(source[1]), reports._value(factor[1])
    if segment <= 0 or source[1] != f"{segment:4d}" or scale <= 0:
        raise ValueError("invalid impedance segment or normalization")
    layout[i + 1] = ("impedance_reference", 78)
    reference = reports.Table(*identity, "impedance_reference", 78, ((segment, scale),))
    i += 2
    labels = tuple(lines[i : i + len(_LABELS)])
    if tuple(" ".join(line.split()) for line in labels) != _LABELS:
        raise ValueError("bad input impedance labels or units")
    i += len(labels)
    rows = []
    while i < len(lines) and lines[i].strip():
        rows.append(tuple(map(reports._value, _columns(lines[i]))))
        layout[i] = ("impedance", 120)
        i += 1
    if not rows:
        raise ValueError("missing input impedance sweep")
    table = reports.Table(*identity, "impedance", 120, tuple(rows), labels)
    return (reference, table), i


def _check_row(row, feed, segment, scale):
    mhz, r, x, magnitude, phase, rn, xn, normalized, angle = row
    # ZPED retains the last source printed by NETWK. The feed table and
    # summary both print its rectangular coordinates to six significant digits.
    if not feed.rows or feed.rows[-1][1] != segment or feed.rows[-1][6:8] != (r, x):
        raise ValueError("impedance summary disagrees with the last source")
    # FREQUENCY is E11.4, whereas the summary uses F9.3.
    if abs(mhz - feed.frequency_mhz) > 0.0005 + 5.1e-5 * feed.frequency_mhz:
        raise ValueError("impedance sweep frequency differs from the feed")
    if not math.isclose(magnitude, math.hypot(r, x), rel_tol=1.1e-5):
        raise ValueError("impedance magnitude differs from the rectangular components")
    error = (phase - math.degrees(math.atan2(x, r)) + 180) % 360 - 180
    if angle != phase or abs(error) > 0.0056 or abs(phase) > 180:
        raise ValueError("inconsistent impedance phase")
    # The two original values and their quotient are rounded separately.
    for raw, ratio in zip((r, x, magnitude), (rn, xn, normalized), strict=True):
        if not math.isclose(raw / scale, ratio, rel_tol=1.6e-5):
            raise ValueError("inconsistent normalized impedance")


def validate(report):
    """Require one complete summary after each requested multi-frequency solve."""
    requests = {}
    count, norm = 1, None
    for job, number, code, ints, values in report.controls:
        if code == "NX":
            count, norm = 1, None
        elif code == "FR":
            count = ints[1] or 1
        elif code == "EX":
            norm = values[2] if ints[0] in (0, 5) and ints[3] == 1 else None
        elif code in ("XQ", "RP"):
            if count > 1 and norm is not None:
                requests[job, number] = count, norm
            count = 1

    groups = defaultdict(list)
    for table in report.tables:
        key = table.job, table.card_number
        if key in requests:
            groups[key].append(table)
        elif table.kind in _KINDS:
            raise ValueError("impedance summary without a matching sweep request")
    for key, (count, norm) in requests.items():
        tables = groups[key]
        feeds = [t for t in tables if t.kind == "feed"]
        if (
            len(feeds) != count
            or tuple(t.kind for t in tables[-2:]) != _KINDS
            or any(t.kind in _KINDS for t in tables[:-2])
            or any(t.identity[:-1] != feeds[-1].identity[:-1] for t in tables[-2:])
        ):
            raise ValueError("missing, misplaced or repeated impedance summary")
        reference, data = tables[-2:]
        ((segment, scale),) = reference.rows
        if len(data.rows) != count:
            raise ValueError("incomplete impedance sweep")
        expected = norm if norm > 0 else max(row[3] for row in data.rows)
        if scale != expected:
            raise ValueError("impedance factor differs from EX or the peak magnitude")
        for row, feed in zip(data.rows, feeds, strict=True):
            _check_row(row, feed, segment, scale)
    return report
