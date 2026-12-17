"""Independent reader for ordinary NEC-2 CP isolation data."""

from collections import defaultdict
from itertools import combinations
import re

from . import reports

_LABELS = (
    "",
    "- - COUPLING BETWEEN - - MAXIMUM - - - FOR MAXIMUM COUPLING - - -",
    "SEG. SEG. COUPLING LOAD IMPEDANCE (2ND SEG.) INPUT IMPEDANCE",
    "TAG/SEG. NO. TAG/SEG. NO. (DB) REAL IMAG. REAL IMAG.",
)
# Numeric columns exclude the literal separators from FORMAT 7.
_START = (1, 6, 11, 19, 24, 29, 36, 49, 62, 76, 89)
_END = (5, 10, 16, 23, 28, 34, 45, 61, 74, 88, 101)
_DB = re.compile(r" *-?\d+\.\d{3}")
_IMPEDANCE = re.compile(r" *-?\d\.\d{5}E[+-]\d\d")


def _columns(line):
    if len(line) != _END[-1]:
        raise ValueError("bad isolation row width")
    fields = []
    previous = 0
    for start, end in zip(_START, _END, strict=True):
        if line[previous:start].strip():
            raise ValueError("missing isolation column separator")
        fields.append(line[start:end])
        previous = end
    return fields


def formats_match(kind, line):
    """Check spelling and precision separately from numerical agreement."""
    if kind != "coupling":
        raise ValueError("expected a coupling table")
    try:
        fields = _columns(line)
    except ValueError:
        return False
    return (
        all(reports.INTEGER.fullmatch(f) for f in fields[:6])
        and bool(_DB.fullmatch(fields[6]))
        and all(_IMPEDANCE.fullmatch(f) for f in fields[7:])
    )


def _section(lines, i, title, layout, identity):
    if title != "ISOLATION DATA":
        return None
    if identity[2] not in ("XQ", "RP", "NE", "NH") or identity[3] is None:
        raise ValueError("isolation data without active solution")
    labels = tuple(lines[i : i + len(_LABELS)])
    if tuple(" ".join(line.split()) for line in labels) != _LABELS:
        raise ValueError("bad isolation labels or units")
    i += len(labels)
    rows = []
    while i < len(lines) and lines[i].strip():
        fields = _columns(lines[i])
        rows.append(
            tuple(map(reports._integer, fields[:6])) + tuple(map(reports._value, fields[6:]))
        )
        layout[i] = ("coupling", len(lines[i]))
        i += 1
    if not rows:
        raise ValueError("missing isolation rows")
    return (reports.Table(*identity, "coupling", 101, tuple(rows), labels),), i


def _target(geometry, tag, ordinal):
    ids = [row[0] for row in geometry if not tag or row[-1] == tag]
    if not 1 <= ordinal <= len(ids):
        raise ValueError("CP segment outside the reported geometry")
    return tag, ordinal, ids[ordinal - 1]


def validate(report):
    """Bind isolation data to the last matching one-port solve in each CP group."""
    if not any(c[2] == "CP" for c in report.controls):
        if any(t.kind == "coupling" for t in report.tables):
            raise ValueError("isolation data without CP")
        return report
    geometry = {}
    by_control = defaultdict(list)
    for table in report.tables:
        if table.kind == "segment":
            geometry[table.job] = table.rows
        else:
            by_control[table.job, table.card_number].append(table)

    previous = None
    targets = []
    count = 0
    for job, number, code, ints, _ in report.controls:
        if code == "CP":
            if previous != "CP":
                targets = []
            count = 0
            if ints[1]:
                targets.append(_target(geometry.get(job, ()), *ints[:2]))
                if ints[3]:
                    targets.append(_target(geometry.get(job, ()), *ints[2:]))
                if len(targets) > 5 or len({s[2] for s in targets}) != len(targets):
                    raise ValueError("too many or duplicate CP targets")
        elif code == "NX":
            targets = []
            count = 0
        # These controls leave MAIN's IFLOW unchanged.
        if code not in ("PT", "PQ") and not (code == "XQ" and ints[0]):
            previous = code
        completed = None
        prior = None
        for table in by_control[job, number]:
            if table.kind == "feed" and count < len(targets) and len(table.rows) == 1:
                if table.rows[0][1] == targets[count][2]:
                    count += 1
                    if count == len(targets) and len(targets) >= 2:
                        completed = table.identity[:-1]
            if table.kind == "coupling":
                if (
                    completed is None
                    or completed != table.identity[:-1]
                    or prior != (*completed, "power")
                ):
                    raise ValueError("isolation data without a completed CP drive sequence")
                expected = tuple(a + b for a, b in combinations(targets, 2))
                if tuple(row[:6] for row in table.rows) != expected:
                    raise ValueError("wrong number, identity or order of isolation pairs")
                completed = None
            prior = table.identity
        if completed is not None:
            raise ValueError("missing isolation data after the final CP drive")
    return report
