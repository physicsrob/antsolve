"""Bind the two PT 2 tables to the echoed incident grid and wire address."""

from collections import defaultdict
import math
import re

from . import incident_reports, reports

_CURRENT = "RECEIVING PATTERN PARAMETERS"
_NORMAL = "NORMALIZED RECEIVING PATTERN"
TITLES = (_CURRENT, _NORMAL)
_KINDS = ("receiving", "receive_reference", "receive_normalized")
_TYPE = {"LINEAR": 1, "RIGHT": 2, "LEFT": 3}
_HEADERS = (
    ("THETA PHI - CURRENT - SEG", "(DEG) (DEG) MAGNITUDE PHASE NO."),
    ("THETA PHI - PATTERN -", "(DEG) (DEG) DB MAGNITUDE"),
)
_F = r" *-?\d+\.\d{2}"
_E = r" \d\.\d{4}E[+-]\d\d"


def _row(line, normalized):
    if normalized:
        if (
            len(line) != 63
            or line[:20] != " " * 20
            or line[27:30] != "   "
            or line[37:41] != "    "
            or line[48:52] != "    "
        ):
            raise ValueError("bad normalized receiving pattern row")
        tokens = line[20:27], line[30:37], line[41:48], line[52:63]
        rules = _F, _F, _F, _E
    else:
        if (
            len(line) != 61
            or line[:10] != " " * 10
            or line[17:20] != "   "
            or line[27:31] != "    "
            or line[42:45] != "   "
            or line[52:56] != "    "
        ):
            raise ValueError("bad receiving current row")
        tokens = line[10:17], line[20:27], line[31:42], line[45:52], line[56:61]
        rules = _F, _F, _E, _F, r" *\d+"
    if not all(re.fullmatch(rule, t) for t, rule in zip(tokens, rules, strict=True)):
        raise ValueError("invalid receiving value precision")
    return tuple(map(reports._value, tokens))


def _field(lines, i, key, pattern, indent, width):
    prefix = " " * indent + key
    if i >= len(lines) or not lines[i].startswith(prefix):
        raise ValueError("incomplete receiving header")
    token = lines[i][len(prefix) :]
    if len(token) != width or not re.fullmatch(pattern, token):
        raise ValueError("invalid receiving parameter")
    return token


def section(lines, i, title, layout, identity):
    if identity[2] != "XQ" or identity[3] is None:
        raise ValueError("receiving pattern without a solved XQ")
    norm = title == _NORMAL
    indent = 41 if norm else 43
    start = i
    if norm:
        factor = reports._value(_field(lines, i, "NORMALIZATION FACTOR=", _E, 41, 11))
        layout[i] = ("receive_reference", len(lines[i]))
        i += 1
    eta = reports._value(_field(lines, i, "ETA=", _F + " DEGREES", indent, 15)[:7])
    wave = _field(lines, i + 1, "TYPE -", r"LINEAR|RIGHT |LEFT  ", indent, 6)
    ratio = reports._value(_field(lines, i + 2, "AXIAL RATIO=", r" *\d+\.\d{3}", indent, 6))
    i += 3
    tables = []
    if norm:
        segment = reports._integer(_field(lines, i, "SEGMENT NO.=", r" *\d+", 41, 5))
        if factor <= 0:
            raise ValueError("nonpositive receiving reference")
        tables.append(reports.Table(*identity, "receive_reference", 73, ((segment, factor),)))
        i += 1
    if tuple(" ".join(x.split()) for x in lines[i : i + 4]) != ("", *_HEADERS[int(norm)], ""):
        raise ValueError("bad receiving pattern labels")
    i += 4
    labels = tuple(lines[start:i])
    rows = []
    kind = "receive_normalized" if norm else "receiving"
    while i < len(lines) and lines[i].strip() and not lines[i].startswith(" ***** DATA CARD"):
        row = _row(lines[i], norm)
        layout[i] = (kind, len(lines[i]))
        rows.append((*row, eta, _TYPE[wave.strip()], ratio))
        i += 1
    if not rows:
        raise ValueError("no receiving samples")
    tables.append(reports.Table(*identity, kind, 63 if norm else 61, tuple(rows), labels))
    return tuple(tables), i


def validate(report):
    """Verify a complete, single-frequency PT 2 sweep in each receiving job."""
    jobs = {job for job, _, code, ints, _ in report.controls if code == "PT" and ints[0] == 2}
    groups = defaultdict(list)
    segments = {}
    for table in report.tables:
        if table.kind in _KINDS and table.job not in jobs:
            raise ValueError("receiving table without a PT 2 command")
        if table.job not in jobs:
            continue
        if table.kind == "patch":
            raise ValueError("unexpected geometry under PT 2")
        if table.kind == "segment":
            segments[table.job] = table.rows
        groups[table.job, table.card_number].append(table)
    for job in jobs:
        wave = segment = retained = None
        selected = segments.get(job, ())
        explicit = False
        count = 0
        for j, number, code, ints, values in report.controls:
            if job != j:
                continue
            if code == "EX":
                if explicit:
                    raise ValueError("unconsumed EX before receiving pattern")
                retained = (ints, values) if ints[0] in _TYPE.values() else None
                wave = retained
                explicit = bool(wave)
            if code in ("FR", "GN", "LD", "KH", "EK") and retained:
                # A changed operator can reuse the previous drive. Only a new
                # explicit EX must be consumed before it can be replaced.
                wave = retained
            if code == "PT":
                segment = None
                selected = segments.get(job, ())
                _, tag, first, last = ints
                eligible = [row for row in selected if not tag or row[-1] == tag]
                if ints[0] == 2:
                    if not (1 <= first <= len(eligible) and last in (0, first)):
                        raise ValueError("bad receiving segment")
                    segment = eligible[first - 1][0]
                elif ints[0] == 0 and first:
                    if not 1 <= first <= (last or first) <= len(eligible):
                        raise ValueError("bad ordinary current range")
                    selected = eligible[first - 1 : last or first]
                elif ints[0] not in (-2, 0):
                    raise ValueError("unsupported PT selection in receiving job")
            tables = groups[job, number]
            if code == "XQ" and wave and not segment and not any(ints + values):
                incident_reports.ordinary_xq(tables, wave, selected)
                wave = None
                explicit = False
            elif code == "XQ" and wave and segment:
                measured = tuple(t.kind for t in tables)
                if (
                    measured[-3:] != _KINDS
                    or any(k not in ("frequency", "soil") for k in measured[:-3])
                    or any(ints + values)
                ):
                    raise ValueError("missing, repeated or misplaced PT 2 table")
                raw, reference, normalized = tables[-3:]
                ((target, scale),) = reference.rows
                (mode, nt, np, option), (theta, phi, eta, dt, dp, ratio) = wave
                if (
                    min(nt, np) <= 0
                    or target != segment
                    or option
                    or not 1 <= nt * np <= 200
                    or len(raw.rows) != nt * np
                    or len(normalized.rows) != nt * np
                ):
                    raise ValueError("wrong PT 2 target or count")
                if scale != max(row[2] for row in raw.rows):
                    raise ValueError("receiving normalization differs from peak")
                for i, (r, q) in enumerate(zip(raw.rows, normalized.rows, strict=True)):
                    if r[4] != segment or r[:2] != q[:2] or r[5:] != q[4:] or r[6] != mode:
                        raise ValueError("inconsistent receiving labels")
                    if (
                        abs(r[0] - (theta + dt * (i % nt))) > 0.00500001
                        or abs(r[1] - (phi + dp * (i // nt))) > 0.00500001
                        or abs(r[5] - eta) > 0.00500001
                        or abs(r[7] - ratio) > 0.00050001
                    ):
                        raise ValueError("receiving direction or polarization differs from EX")
                    if (
                        abs(r[3]) > 180
                        or not 0 <= q[3] <= 1
                        or not math.isclose(q[3], r[2] / scale, rel_tol=1.6e-4)
                    ):
                        raise ValueError("bad receiving phase or normalized magnitude")
                    expected = -999.99 if q[3] < 1e-20 else 20 * math.log10(q[3])
                    if abs(expected - q[2]) > 0.0056:
                        raise ValueError("inconsistent normalized receiving level")
                count += 1
                wave = None
                explicit = False
            elif any(t.kind in _KINDS or t.kind == "incident" for t in tables):
                raise ValueError("receiving data without a matching EX and PT 2")
        if not count or wave:
            raise ValueError("incomplete receiving job")
    return jobs
