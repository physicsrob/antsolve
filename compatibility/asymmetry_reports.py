"""Decode the two-line NETWK diagnostic from ordinary voltage network reports."""

from dataclasses import replace
import re

from . import reports

_HEADING = " " * 27 + "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -"
_MAXIMUM = re.compile(
    r"   MAXIMUM RELATIVE ASYMMETRY OF THE DRIVING POINT ADMITTANCE MATRIX IS"
    r" (\d\.\d{3}E[+-]\d\d) FOR SEGMENTS(.{5}) AND(.{5})"
)
_RMS = re.compile(r"   RMS RELATIVE ASYMMETRY IS (\d\.\d{3}E[+-]\d\d)")


def _read(layout, pos):
    """The final declaration and the terminal heading bracket FORMAT 58."""
    if (
        pos < 9
        or layout[pos - 9] not in (("NT", 123), ("TL", 123))
        or layout[pos - 8 : pos - 5] != [""] * 3
        or layout[pos - 3 : pos] != [""] * 3
    ):
        raise ValueError("missing or misplaced network asymmetry")
    first, second = layout[pos - 5 : pos - 3]
    maximum = _MAXIMUM.fullmatch(first) if isinstance(first, str) else None
    rms = _RMS.fullmatch(second) if isinstance(second, str) else None
    if not maximum or not rms:
        raise ValueError("invalid network asymmetry labels or precision")
    a, b = map(reports._integer, maximum.groups()[1:])
    if (maximum[2], maximum[3]) != (f"{a:5d}", f"{b:5d}"):
        raise ValueError("bad asymmetry segment columns")
    peak, average = reports._value(maximum[1]), reports._value(rms[1])
    if average > peak:
        raise ValueError("RMS exceeds maximum asymmetry")
    layout[pos - 5] = ("asymmetry", 108)
    layout[pos - 4] = ("asymmetry", 38)
    return a, b, peak, average


def _order(tables, index, kinds):
    """Undo the printer's grouping by kind with the original NT/TL echo order."""
    terminal = tables[index]
    identity = terminal.identity[:-1]
    if index + 1 == len(tables) or tables[index + 1].identity != (*identity, "feed"):
        raise ValueError("network asymmetry without a matching voltage drive")
    k = index
    declarations = {}
    count = 0
    while k and tables[k - 1].kind in ("NT", "TL"):
        k -= 1
        t = tables[k]
        if t.identity[:-1] != identity or t.kind in declarations:
            raise ValueError("inconsistent network declarations")
        declarations[t.kind] = iter(t.rows)
        count += len(t.rows)
    if not count or len(kinds) < count:
        raise ValueError("missing network declarations")
    order = {}
    for kind in kinds[-count:]:
        if kind not in declarations or (row := next(declarations[kind], None)) is None:
            raise ValueError("network declarations differ from control echoes")
        for segment in (row[1], row[3]):
            order.setdefault(segment, len(order))
    if set(order) != {row[1] for row in terminal.rows}:
        raise ValueError("network declarations and terminal segments disagree")
    for row in tables[index + 1].rows:
        order.setdefault(row[1], len(order))
    return order


def validate(report):
    """Bind requested diagnostics to terminal tables, preserving exact layout positions."""
    active = False
    kinds = ()
    requested = {}
    for job, number, code, ints, _ in report.controls:
        if code == "NX":
            active = False
            kinds = ()
        elif code == "EX":
            active = ints[0] == 0 and ints[3] == 10
        elif code in ("NT", "TL"):
            # Only the last group (up to NETMX cards) can reach a solve.
            kinds = (*kinds[-29:], code)
        elif active and code in ("XQ", "NE", "NH", "RP"):
            requested[job, number] = kinds

    layout = list(report.layout)
    headings = iter(i for i, line in enumerate(layout) if line == _HEADING)
    tables = []
    for i, t in enumerate(report.tables):
        if t.kind == "terminal":
            pos = next(headings, None)
            if pos is None:
                raise ValueError("missing network terminal heading")
            key = t.job, t.card_number
            if key in requested:
                row = _read(layout, pos)
                order = _order(report.tables, i, requested[key])
                a, b = row[:2]
                if a not in order or b not in order or order[a] <= order[b]:
                    raise ValueError("invalid asymmetry segment pair")
                tables.append(reports.Table(*t.identity[:-1], "asymmetry", 108, (row,)))
        tables.append(t)
    if any(
        isinstance(line, str)
        and line.startswith(("   MAXIMUM RELATIVE ASYMMETRY", "   RMS RELATIVE ASYMMETRY"))
        for line in layout
    ):
        raise ValueError("unexpected network asymmetry diagnostic")
    if len(tables) == len(report.tables):
        return report
    return replace(report, layout=tuple(layout), tables=tuple(tables))
