"""Independent reader for the additional NT, TL and connection-point tables.

The last table uses exactly the source table's columns. Its current is the
wire current at a connection point, which may differ from the source current
at the very same segment. Keep the two tables separate throughout scoring.
"""

from . import reports

_TERMINALS = "STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS"


def _declaration(line, kind):
    if len(line) != 123 or line[:3] != "   ":
        raise ValueError("bad network declaration width")
    terminals = tuple(reports._integer(line[i : i + 6]) for i in range(3, 27, 6))
    values = tuple(reports._value(line[i : i + 14]) for i in range(28, 112, 14))
    if line[27] != " ":
        raise ValueError("missing network column separator")
    suffix = line[112:]
    if kind == "TL":
        if suffix not in ("   STRAIGHT", "   CROSSED "):
            raise ValueError("invalid line type")
        values += (1 if suffix == "   STRAIGHT" else -1,)
    elif suffix != " " * 11:
        raise ValueError("unexpected line type")
    return terminals + values


def _section(lines, i, title, layout, identity):
    if title not in ("NETWORK DATA", _TERMINALS):
        return None
    if identity[2] not in ("RP", "XQ", "NH", "NE") or identity[3] is None:
        raise ValueError("network without active frequency or trigger")
    if title == _TERMINALS:
        width, rows, i, labels = reports._table(lines, i, "feed", layout)
        return (reports.Table(*identity, "terminal", width, rows, labels),), i

    tables = []
    while i < len(lines):
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i == len(lines) or not lines[i].lstrip().startswith("- FROM -"):
            break
        labels = tuple(lines[i : i + 3])
        if "TRANSMISSION LINE" in labels[0]:
            kind = "TL"
        elif "ADMITTANCE MATRIX ELEMENTS" in labels[0]:
            kind = "NT"
        else:
            raise ValueError("unknown network header")
        i += 3
        rows = []
        while i < len(lines) and reports.ROW.match(lines[i]):
            rows.append(_declaration(lines[i], kind))
            layout[i] = (kind, len(lines[i]))
            i += 1
        if not rows:
            raise ValueError("no network declaration rows")
        tables.append(reports.Table(*identity, kind, 123, tuple(rows), labels))
    if not tables:
        raise ValueError("no network data")
    return tuple(tables), i


def read_report(text):
    """Read the original report tables plus NT, TL and terminal rows."""
    return reports.read_report(text, extra_section=_section)
