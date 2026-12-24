"""Decode direct mixed wire/surface listings without importing the candidate.

Patch geometry uses metres and square metres. The current table has a separate
ID line, coordinates in wavelengths, two complex tangential components in polar
form and three Cartesian components in rectangular form, all in A/m.
"""

import re

from . import networks, patterns, reports

_TOTAL = re.compile(r"   TOTAL PATCHES USED=(.{5})      NO. PATCHES IN A SYMMETRIC CELL=(.{5})")
# Verify the meaning and order of the labels while retaining exact spacing in layout.
_HEADERS = {
    "patch": (
        "",
        "COORDINATES IN METERS",
        "",
        "PATCH COORD. OF PATCH CENTER UNIT NORMAL VECTOR PATCH COMPONENTS OF UNIT TANGENT VECTORS",
        "NO. X Y Z X Y Z AREA X1 Y1 Z1 X2 Y2 Z2",
    ),
    "patch_current": (
        "",
        "DISTANCE IN WAVELENGTHS",
        "CURRENT IN AMPS/METER",
        "",
        "- - SURFACE COMPONENTS - - - - - RECTANGULAR COMPONENTS - - -",
        "PATCH CENTER TANGENT VECTOR 1 TANGENT VECTOR 2 X Y Z",
        "X Y Z MAG. PHASE MAG. PHASE REAL IMAG. REAL IMAG. REAL IMAG.",
    ),
}

# End column and decimals. Negative entries are exponential fields.
_DATA = (
    (15, 5),
    (25, 5),
    (35, 5),
    (44, 4),
    (52, 4),
    (60, 4),
    (70, 5),
    (79, 4),
    (87, 4),
    (95, 4),
    (104, 4),
    (112, 4),
    (120, 4),
)
_CURRENT = (
    (8, 3),
    (15, 3),
    (22, 3),
    (33, -4),
    (41, 2),
    (52, -4),
    (60, 2),
    (70, -2),
    (80, -2),
    (90, -2),
    (100, -2),
    (110, -2),
    (120, -2),
)
_DECIMAL = {
    **{n: re.compile(rf" *-?\d+\.\d{{{n}}}") for n in (2, 3, 4, 5)},
    **{-n: re.compile(rf" *-?\d\.\d{{{n}}}E[+-]\d\d") for n in (2, 4)},
}


def _columns(line, current):
    if len(line) != 120 or line[0] != " ":
        raise ValueError("invalid patch row width or margin")
    if not current and any(line[i] != " " for i in (35, 70, 95)):
        raise ValueError("missing patch column separator")
    start = 1 if current else 5
    for end, digits in _CURRENT if current else _DATA:
        yield line[start:end], digits
        start = end


def _saved_patch_limit(lines, i):
    """Only an earlier GF header in this job can explain SUBPH's overflow."""
    for j in range(i - 1, 0, -1):
        if lines[j].strip() == "- - - - COMMENTS - - - -":
            break
        if (
            lines[j].strip()
            == "** NUMERICAL GREEN'S FUNCTION                                                     **"
        ):
            match = re.fullmatch(
                r"     \*\* NO\. SEGMENTS =.{4}          NO\. PATCHES =(.{4}) +\*\*", lines[j + 1]
            )
            if match:
                return reports._integer(match[1])
    return 0


_WAVE = re.compile(
    r"    PLANE WAVE    THETA=(.{7}) DEG,  PHI=(.{7}) DEG,  ETA=(.{7})"
    r" DEG,  TYPE -(LINEAR|RIGHT |LEFT  )=  AXIAL RATIO=(.{6})"
)
_POLARIZATION = {"LINEAR": 1, "RIGHT ": 2, "LEFT  ": 3}


def _incident(lines, i, layout, identity):
    """Read the fixed F7.2 angles, A6 polarization and F6.3 axial ratio."""
    if identity[2] not in ("NE", "NH", "RP", "XQ") or identity[3] is None:
        raise ValueError("incident wave without an active trigger or frequency")
    if i + 2 >= len(lines) or lines[i] or lines[i + 2] or not (m := _WAVE.fullmatch(lines[i + 1])):
        raise ValueError("malformed plane-wave excitation")
    if not all(re.fullmatch(r" *-?\d+\.\d{2}", s) for s in m.groups()[:3]) or not re.fullmatch(
        r" *-?\d+\.\d{3}", m[5]
    ):
        raise ValueError("invalid incident field precision")
    row = (*map(reports._value, m.groups()[:3]), _POLARIZATION[m[4]], reports._value(m[5]))
    if not 0 <= row[4] <= 1:
        raise ValueError("invalid incident axial ratio")
    layout[i + 1] = ("incident", 107)
    return (reports.Table(*identity, "incident", 107, (row,)),), i + 2


def _section(lines, i, title, layout, identity):
    if title == "NORMALIZED GAIN":
        return patterns.normalized(lines, i, title, layout, identity)
    if title == "RADIATED FIELDS NEAR GROUND":
        return patterns.ground_wave(lines, i, title, layout, identity)
    if title == "EXCITATION":
        return _incident(lines, i, layout, identity)
    if title not in ("SURFACE PATCH DATA", "SURFACE PATCH CURRENTS"):
        return networks._section(lines, i, title, layout, identity)
    current = title == "SURFACE PATCH CURRENTS"
    if current:
        if identity[2] not in ("RP", "XQ", "NE", "NH") or identity[3] is None:
            raise ValueError("patch currents without active frequency or trigger")
        kind = "patch_current"
    else:
        if identity[1:] != (0, None, None):
            raise ValueError("unexpected surface geometry")
        identity = (identity[0], 0, "GE", 0.0)
        kind = "patch"
    header_size = len(_HEADERS[kind])
    labels = tuple(lines[i : i + header_size])
    i += header_size
    if tuple(" ".join(s.split()) for s in labels) != _HEADERS[kind]:
        raise ValueError(f"bad {kind} columns or units")

    rows = []
    while i < len(lines) and lines[i].strip():
        index = len(rows) + 1
        if lines[i][:5] != f"{index:5d}":
            raise ValueError(f"expected {kind} number {index}")
        if current:
            if len(lines[i]) != 5 or i + 1 == len(lines):
                raise ValueError("invalid or incomplete patch current pair")
            layout[i] = ("patch_id", 5)
            i += 1
        suppressed = not current and lines[i][25:35] == "*" * 10
        if suppressed and index > _saved_patch_limit(lines, i):
            raise ValueError("invalid overflow outside a saved patch")
        # SUBPH assigns 10000 m. F10.5 cannot represent it. Keep a separate
        # layout token so even an adjacent printed height cannot substitute.
        fields = tuple(
            10000.0 if suppressed and k == 2 else reports._value(token)
            for k, (token, _) in enumerate(_columns(lines[i], current))
        )
        rows.append((index, *fields))
        layout[i] = ("suppressed_patch" if suppressed else kind, len(lines[i]))
        i += 1
    if not rows:
        raise ValueError(f"missing {kind} rows")
    return (reports.Table(*identity, kind, 120, tuple(rows), labels),), i


def read_report(text):
    """Keep patch specifications literal, bind one current table to each solution."""
    report = reports.read_report(
        text, extra_section=_section, allow_incident=True, allow_discontinuity=True
    )
    totals = []
    for line in report.layout:
        if isinstance(line, str) and (m := _TOTAL.fullmatch(line)):
            total, cell = map(reports._integer, m.groups())
            if cell <= 0 or total <= 0 or total % cell:
                raise ValueError("bad patch total")
            totals.append(total)
    sizes = {}
    expected = None
    for table in report.tables:
        if expected is not None and table.kind not in ("current", "charge", "patch_current"):
            raise ValueError("missing or out-of-order patch currents")
        if table.kind == "patch":
            if table.job in sizes:
                raise ValueError("duplicate surface geometry")
            sizes[table.job] = len(table.rows)
        elif table.kind in ("feed", "incident") and table.job in sizes:
            expected = table.identity[:-1]
        elif table.kind == "patch_current":
            if expected != table.identity[:-1] or sizes.get(table.job) != len(table.rows):
                raise ValueError("unmatched or incomplete patch currents")
            expected = None
    if totals != list(sizes.values()) or expected is not None:
        raise ValueError("missing or incomplete surface listing")
    return report
