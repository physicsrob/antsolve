"""Extract observable work from one voltage-driven NEC2DX dipole listing."""

import hashlib
import json

from ..reports import read_report


def _cut(*phis):
    return tuple((theta, phi) for phi in phis for theta in range(91))


# Encode a grid by name only after matching every coordinate in order.
GRIDS = {
    "XQ1": _cut(0),
    "XQ2": _cut(90),
    "XQ3": _cut(0, 90),
    "RP": tuple((theta, phi) for phi in (15, 75) for theta in (30, 75, 120)),
    "RP_ground": tuple((theta, phi) for phi in (15, 75) for theta in (30, 75)),
    "RP2": ((20, 10), (35, 10)),
    "NE": ((0.1, 0.1, 0.5), (0.12, 0.1, 0.5)),
    "NH": ((0.15, 0.2, 0.5), (0.15, 0.22, 0.5)),
}
TITLES = {
    "- - - ANTENNA INPUT PARAMETERS - - -": "feed",
    "- - - CURRENTS AND LOCATION - - -": "current",
    "- - - CHARGE DENSITIES - - -": "charge",
    "- - - POWER BUDGET - - -": "power",
    "- - - NEAR ELECTRIC FIELDS - - -": "NE",
    "- - - NEAR MAGNETIC FIELDS - - -": "NH",
    "- - - RADIATION PATTERNS - - -": "RP",
}
ENVIRONMENTS = {
    "FREE SPACE": -1,
    "PERFECT GROUND": 1,
    "FINITE GROUND.  REFLECTION COEFFICIENT APPROXIMATION": 0,
}


TABLE_KINDS = frozenset(TITLES.values()) | {"frequency"}


def _identity(table):
    rows, kind = table.rows, table.kind
    if kind == "frequency":
        return [rows[0][0]]
    if kind == "feed":
        if any(r[0] != 1 or r[3] != 0 for r in rows):
            raise ValueError("unexpected tag or imaginary voltage")
        return [[r[1], r[2]] for r in rows]
    if kind in ("current", "charge"):
        first, last = rows[0][0], rows[-1][0]
        if [r[:2] for r in rows] != [(i, 1) for i in range(first, last + 1)]:
            raise ValueError("noncontiguous segment range or wrong tag")
        return [first, last]
    if kind == "power":
        return [len(rows)]
    points = tuple(r[: 2 if kind == "RP" else 3] for r in rows)
    for name, grid in GRIDS.items():
        if points == grid:
            return [name, len(rows)]
    raise ValueError(f"unexpected {kind} grid")


def trace(probe, text):
    """Join the report reader's rows to raw headings, matrix records and echoes."""
    report = read_report(text)
    for i, (card, echo) in enumerate(zip(probe.controls, report.controls, strict=True), 1):
        code, *tokens = card.split()
        values = list(map(float, tokens)) + [0] * (10 - len(tokens))
        if echo != (1, i, code, tuple(values[:4]), tuple(values[4:])):
            raise ValueError(f"different control echo at {i}")
    # The shared reader supplies the rows. This independent pass verifies
    # their placement and records work outside those result tables.
    tables = iter(t for t in report.tables if t.kind in TABLE_KINDS)
    events, waves, replacements = [], [], []
    serial = 0
    mhz = None
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("***** DATA CARD NO."):
            serial += 1
        elif line.startswith("WHEN MULTIPLE FREQUENCIES ARE REQUESTED"):
            replacements.append((1, serial, probe.controls[serial - 1][:2]))
            events.append([serial, "replace"])
        elif line.startswith("APPROXIMATE INTEGRATION EMPLOYED"):
            events.append([serial, "KH", float(line.split()[-3])])
        elif line == "THE EXTENDED THIN WIRE KERNEL WILL BE USED":
            events.append([serial, "EK"])
        elif line == "- - - STRUCTURE IMPEDANCE LOADING - - -":
            events.append([serial, "loading"])
        elif line == "THIS STRUCTURE IS NOT LOADED":
            events.append([serial, "unloaded"])
        elif line.endswith(" SERIES"):
            tag, first, last, r, _ = line.split()
            if tag != "1" or first != last:
                raise ValueError("unexpected load selection")
            events.append([serial, "LD", int(first), float(r)])
        elif line == "- - - ANTENNA ENVIRONMENT - - -":
            events.append([serial, "environment"])
        elif line in ENVIRONMENTS:
            events.append([serial, "GN", ENVIRONMENTS[line]])
        elif line == "- - - MATRIX TIMING - - -":
            events.append([serial, "timing"])
        elif line.startswith("FILL="):
            if "FACTOR=" not in line:
                raise ValueError("incomplete matrix timing")
            events.append([serial, "matrix"])
        elif line.startswith("FREQUENCY=") or line in TITLES:
            table = next(tables, None)
            kind = TITLES.get(line, "frequency")
            if kind == "frequency":
                mhz = float(line.split("=")[1].split()[0])
            code = probe.controls[serial - 1][:2]
            if table is None or table.identity != (1, serial, code, mhz, kind):
                raise ValueError(f"report reader disagrees with {kind} at card {serial}")
            if kind == "frequency":
                waves.append(table.rows[0][1])
            events.append([serial, kind, *_identity(table)])
    if (
        serial != len(probe.controls)
        or tuple(replacements) != report.near_replacements
        or next(tables, None) is not None
    ):
        raise ValueError("unpaired control, warning or table")
    layout = json.dumps(report.layout, separators=(",", ":")).encode("ascii")
    return {
        "layout_sha256": hashlib.sha256(layout).hexdigest(),
        "events": events,
        "wavelengths_m": waves,
    }
