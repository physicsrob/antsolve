"""Independently read the EX 0 / EX 5 input impedance sweep in MAIN."""

from collections import defaultdict
import math
import re

from . import reports
from .fortran import driver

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


def _matches_deck(report, deck):
    """Confirm the single-frequency request independently of the two echoes."""
    if not deck or len(report.layout) < 5:
        return False
    if report.layout[4] == " " * 33 + "*" * 45:
        profile = driver.DX
    elif report.layout[4] == " " * 33 + "*" * 36:
        profile = driver.I3
    else:
        return False
    try:
        lines = iter(deck.decode("ascii").splitlines())
        if not any(line.startswith("GE") for line in lines):
            return False
        for number, (line, control) in enumerate(zip(lines, report.controls, strict=True), 1):
            code, integers, values = driver._fields(line, profile)
            # MAIN echoes six significant digits, even for higher-precision inputs.
            echoed = tuple(float(f"{v:.5E}") for v in values)
            if control != (1, number, code, tuple(integers), echoed):
                return False
    except ValueError:
        return False
    return True


def verified_single(report, deck):
    """Recognize one wire voltage solve where MAIN cannot print a sweep table.

    Only the first XQ, RP, NE or NH solves. Subsequent observations may
    reuse the solution. The common coverage checks still require every
    source, segment and observation in order and check explicit FR values.
    """
    if not _matches_deck(report, deck):
        return False
    codes = [c[2] for c in report.controls]
    triggers = {"XQ", "RP", "NE", "NH"}
    first = next((i for i, key in enumerate(codes) if key in triggers), None)
    if (
        first is None
        or codes[-1] != "EN"
        or set(codes[:first]) - {"EX", "FR", "LD", "GN", "EK", "KH"}
        or set(codes[first:-1]) - triggers
        or codes.count("EX") != 1
        or codes.count("FR") > 1
    ):
        return False
    ex = report.controls[codes.index("EX")]
    if ex[3][0] != 0 or ex[3][3] != 1:
        return False
    if "FR" in codes:
        mode, count, *_ = report.controls[codes.index("FR")][3]
        if mode not in (0, 1) or count not in (0, 1):
            return False

    # MAIN 70, 72 and 119 return to input before 120 when NFRQ=1.
    # An extra solve, a misplaced feed or a summary invalidates this proof.
    kinds = [t.kind for t in report.tables]
    ground = next((ints[0] for _, _, key, ints, _ in reversed(report.controls) if key == "GN"), -1)
    if ground not in (-1, 0, 1, 2):
        return False
    expected = ["segment", "frequency"]
    if ground in (0, 2):
        expected.append("soil")
    expected.extend(("feed", "current", "power"))
    end = len(expected)
    if kinds[:end] != expected or set(kinds[end:]) - {"NE", "NH", "RP", "range", "average"}:
        return False
    mhz = report.tables[1].frequency_mhz
    if "FR" not in codes and mhz != 299.8:
        return False
    if any(t.identity[:-1] != (1, first + 1, codes[first], mhz) for t in report.tables[1:end]):
        return False
    feed = report.tables[end - 3]
    voltage = ex[4][:2]
    if math.hypot(*voltage) < 1e-20:
        voltage = (1.0, 0.0)
    return len(feed.rows) == 1 and feed.rows[0][2:4] == voltage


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
