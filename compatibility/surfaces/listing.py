"""Count and compare whole tables by frequency, section, ordered row and field."""

from collections import Counter
from decimal import Decimal
import re

from compatibility import reports
from compatibility.models import observations
from compatibility.paper_tables import FIELDS, numbers, records, value

COLUMNS = {
    **FIELDS,
    "terminal": FIELDS["feed"],
    "power": reports.POWER,
    "range": ("range_m", "scale", "phase"),
}
FREQUENCY = re.compile(r"(?m)^ +FREQUENCY= +(\S+) MHZ *$")
TERMINALS = "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -"


def tables(text, plan):
    """Handle three layouts outside the guide examples, retaining extra readings."""
    lines = text.splitlines()
    extras = []
    skip = set()
    for i, line in enumerate(lines):
        if line.strip() == TERMINALS:
            j = i + 4
            while lines[j].strip():
                extras.append(("terminal", numbers("feed", lines[j])))
                j += 1
        elif line.strip() == "- - - POWER BUDGET - - -":
            vals = []
            for j, key in enumerate(reports.POWER, i + 2):
                label, raw = lines[j].split("=")
                token, unit = raw.split()
                if key != label.strip() or unit != ("PERCENT" if key == "EFFICIENCY" else "WATTS"):
                    raise ValueError("unexpected power entry")
                value("power", key, token)
                vals.append(token)
            extras.append(("power", tuple(vals)))
        elif line.lstrip().startswith("RANGE="):
            m = reports.RANGE.fullmatch(line)
            n = reports.RANGE_FACTOR.fullmatch(lines[i + 1])
            if not m or not n or Decimal(m[1]) != plan.range_m or Decimal(n[1]) * plan.range_m != 1:
                raise ValueError("unexpected finite-range header")
            value("range", "phase", n[2].strip())
            extras.append(("range", (m[1].strip(), n[1].strip(), n[2].strip())))
            if lines[i + 2].strip():
                raise ValueError("missing range boundary")
            skip.update((i, i + 1, i + 2))
    if (
        sum(k == "power" for k, _ in extras) != bool(plan.feeds)
        or sum(k == "range" for k, _ in extras) != bool(plan.range_m)
        or text.count("CROSSED") != plan.controls.count("TL")
    ):
        raise ValueError("unexpected power, range or line count")
    # Some sections end at the next echo with no intervening blank line.
    prepared = "\n".join(line for i, line in enumerate(lines) if i not in skip).replace(
        " ***** DATA CARD", "\n ***** DATA CARD"
    )
    cells = list(records(prepared, 1))
    counts = Counter((key[1], key[2]) for key, _ in cells)
    if tuple((k, c) for (_, k), c in counts.items()) != plan.sections:
        raise ValueError("missing, extra or short section")
    rows = [(key[2], vals) for key, vals in cells] + extras
    for kind, expected in (("feed", plan.feeds), ("terminal", plan.terminals)):
        if tuple((int(v[0]), int(v[1])) for k, v in rows if k == kind) != expected:
            raise ValueError("unexpected tag or absolute source/terminal segment")
    for (_, _, kind, index), vals in cells:
        if kind == "wire" and int(vals[0]) != index:
            raise ValueError("wire index mismatch")
    return rows


def read(text, plan):
    if observations.shape(text, 1) != f"{plan.n}/{plan.m}":
        raise ValueError("geometry mismatch")
    echoes = [
        (int(m[1]), m[2]) for line in text.splitlines() if (m := reports.ECHO.fullmatch(line))
    ]
    if echoes != list(enumerate(plan.controls, 1)):
        raise ValueError("control echo mismatch")
    _, *parts = FREQUENCY.split(text)
    if parts[::2] != [f"{float(f):.4E}" for f in plan.mhz]:
        raise ValueError("frequency mismatch")
    for part in parts[1::2]:
        if sum(bool(reports.TIMERS.fullmatch(line)) for line in part.splitlines()) != 1:
            raise ValueError("expected one fill per frequency")
    return [tables(part, plan) for part in parts[1::2]]


def changes(left, right):
    """Return a ledger of differing tokens. A signed zero counts separately."""
    for i, ((k, a), (j, b)) in enumerate(zip(left, right, strict=True), 1):
        if k != j:
            raise ValueError("unpaired table")
        for field, x, y in zip(COLUMNS[k], a, b, strict=True):
            if x != y:
                zero = int(value(k, field, x) == value(k, field, y))
                if zero and Decimal(x) != 0:
                    raise ValueError("unexpected spelling")
                yield dict(ordinal=i, kind=k, field=field, left=x, right=y, signed_zero=zero)
