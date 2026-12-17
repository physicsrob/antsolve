"""Decode the asymmetry and pivot diagnostics in voltage network reports."""

from dataclasses import replace
import re

from . import reports

_HEADING = " " * 27 + "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -"
_MAXIMUM = re.compile(
    r"   MAXIMUM RELATIVE ASYMMETRY OF THE DRIVING POINT ADMITTANCE MATRIX IS"
    r" (\d\.\d{3}E[+-]\d\d) FOR SEGMENTS(.{5}) AND(.{5})"
)
_RMS = re.compile(r"   RMS RELATIVE ASYMMETRY IS (\d\.\d{3}E[+-]\d\d)")
_PIVOT = re.compile(r" PIVOT\((.{3})\)=  (\d\.\d{8}E[+-]\d\d)")


def _asymmetry(layout, end):
    """NETWK prints FORMAT 58 after the declarations, before FACTR warnings."""
    if (
        end < 6
        or layout[end - 6] not in (("NT", 123), ("TL", 123))
        or layout[end - 5 : end - 2] != [""] * 3
    ):
        raise ValueError("missing or misplaced network asymmetry")
    first, second = layout[end - 2 : end]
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
    layout[end - 2] = ("asymmetry", 108)
    layout[end - 1] = ("asymmetry", 38)
    return a, b, peak, average


def _pivots(layout, start, end, floating):
    """Warnings name strictly increasing steps of the floating-terminal solve."""
    rows = []
    previous = 0
    for i in range(start, end):
        match = _PIVOT.fullmatch(layout[i])
        if not match:
            raise ValueError("invalid network pivot columns")
        step = reports._integer(match[1])
        squared = reports._value(match[2])
        if match[1] != f"{step:3d}" or not previous < step <= min(30, floating):
            raise ValueError("invalid network pivot step")
        if match[2] != f"{squared:.8E}" or not 0 <= squared < 1e-10:
            raise ValueError("invalid network pivot squared magnitude")
        # Preserve the signed exponent in the layout even across a decade boundary.
        layout[i] = ("network_pivot", 28, match[2][-3:])
        rows.append((step, squared))
        previous = step
    return tuple(rows)


def _order(tables, index, kinds):
    """Undo the printer's grouping by kind with the original NT/TL echo order."""
    terminal = tables[index]
    identity = terminal.identity[:-1]
    if index + 1 == len(tables) or tables[index + 1].identity != (*identity, "feed"):
        raise ValueError("network diagnostic without a matching voltage drive")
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


def _diagnostics(layout, tables, i, pos, active, kinds):
    # Three blank lines separate the final diagnostic from the terminal heading.
    start = end = pos - 3
    while start > 0:
        line = layout[start - 1]
        if not isinstance(line, str) or not line.startswith(" PIVOT("):
            break
        start -= 1
    if not active and start == end:
        return
    if start < 1 or layout[end:pos] != [""] * 3:
        raise ValueError("misplaced network diagnostic")
    identity = tables[i].identity[:-1]
    order = _order(tables, i, kinds)
    if active:
        row = _asymmetry(layout, start)
        a, b = row[:2]
        if a not in order or b not in order or order[a] <= order[b]:
            raise ValueError("invalid asymmetry segment pair")
        yield reports.Table(*identity, "asymmetry", 108, (row,))
    elif layout[start - 1] not in (("NT", 123), ("TL", 123)):
        raise ValueError("misplaced network pivot")
    if start < end:
        driven = {row[1] for row in tables[i + 1].rows}
        rows = _pivots(layout, start, end, len(order.keys() - driven))
        yield reports.Table(*identity, "network_pivot", 28, rows)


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
        elif code in ("XQ", "NE", "NH", "RP"):
            requested[job, number] = active, kinds

    layout = list(report.layout)
    headings = iter(i for i, line in enumerate(layout) if line == _HEADING)
    tables = []
    for i, t in enumerate(report.tables):
        if t.kind == "terminal":
            pos = next(headings, None)
            if pos is None:
                raise ValueError("missing network terminal heading")
            options = requested.get((t.job, t.card_number), (False, ()))
            tables.extend(_diagnostics(layout, report.tables, i, pos, *options))
        tables.append(t)
    for line in layout:
        if not isinstance(line, str):
            continue
        if line.startswith(("   MAXIMUM RELATIVE ASYMMETRY", "   RMS RELATIVE ASYMMETRY")):
            raise ValueError("unexpected network asymmetry diagnostic")
        # CM and CE can quote a diagnostic in either fixed-width comment layout.
        if line.lstrip().upper().startswith("PIVOT") and not (
            line.startswith(" " * 25) and len(line) in (101, 103)
        ):
            raise ValueError("unexpected or malformed pivot diagnostic")
    if len(tables) == len(report.tables):
        return report
    return replace(report, layout=tuple(layout), tables=tuple(tables))
