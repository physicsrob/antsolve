"""Join echoes to network tables, source or wave, currents, power and pattern."""

import json
import re

from .. import reports
from ..fortran.build import sha
from ..lineage.cards import fixed_records
from ..models import observations
from . import deck

ORDINAL_STOP = (
    "CHECK DATA, PARAMETER SPECIFYING SEGMENT POSITION IN A GROUP OF EQUAL TAGS MUST NOT BE ZERO"
)
NETWORKS = {
    # The tables use absolute segments. TL lengths have already been inferred.
    ("", (0.02, 0.005, -0.01, -0.002, 0.015, 0.001)): "NT",
    ("STRAIGHT", (50, 0.35, 0, 0, 0, 0)): "TL",
    ("CROSSED", (50, 0.35, 0, 0, 0, 0)): "TX",
}
TERMINALS = [(1, 4), (2, 11)]


def _definition(line):
    words = line.split()
    if words[:4] != ["1", "4", "2", "11"] or len(words) not in (10, 11):
        raise ValueError("wrong network ports or field count")
    key = ("".join(words[10:]), tuple(map(float, words[4:10])))
    if key not in NETWORKS:
        raise ValueError(f"unexpected network {key}")
    return NETWORKS[key]


def _rows_sha(rows):
    return sha(json.dumps(rows, separators=(",", ":")).encode("ascii"))


def _echo(line, serial, expected):
    m = reports.ECHO.fullmatch(line)
    if not m or int(m[1]) != serial or m[2] != expected[0]:
        raise ValueError("bad control number or type")
    values = [
        int(m[3]),
        *(int(m[4][j : j + 6]) for j in range(0, 18, 6)),
        *(reports._value(m[5][j : j + 13]) for j in range(0, 78, 13)),
    ]
    if values != list(map(float, expected[1:])):
        raise ValueError("control values changed")


def _pattern(rows):
    points = range(91) if len(rows) == 91 else [65]
    if [r[:2] for r in rows] != [(x, 0) for x in points]:
        raise ValueError("unexpected RP grid")
    return dict(rows=len(rows), theta65=rows[65 if len(rows) == 91 else 0], sha256=_rows_sha(rows))


def _solve(rows, names, ports, feed, wave, asymmetry):
    if [r[:2] for r in rows] != [(i, 1 if i <= 7 else 2) for i in range(1, 15)]:
        raise ValueError("incomplete or misnumbered current table")
    if (feed is None) == (wave is None):
        raise ValueError("expected one excitation")
    if feed and (feed[:2] not in TERMINALS or feed[2:4] not in ((1, 0), (2, 0))):
        raise ValueError("unexpected feed")
    if bool(names) != bool(ports) or (ports and sorted(r[:2] for r in ports) != TERMINALS):
        raise ValueError("inconsistent network terminals")
    return dict(
        wave=wave,
        feed=feed,
        definitions=names,
        terminals=ports,
        asymmetry=asymmetry,
        segment4=rows[3][6:],
        segment11=rows[10][6:],
        currents_sha256=_rows_sha(rows),
    )


def trace(name, text):
    """Require a full run or the one observed prefix ending at the ordinal diagnostic."""
    lines = text.splitlines()
    if not lines:
        raise ValueError("empty listing")
    stopped = lines[-1].strip() == ORDINAL_STOP
    if stopped:
        if name != "stop" or observations.EN.search(text) or observations.TRAILER.search(text):
            raise ValueError("unexpected ordinal diagnostic")
    elif observations.shape(text, 1) != "14/0":
        raise ValueError("wrong geometry")
    # The omitted CM/CE and three fixed geometry records precede all controls.
    controls = list(fixed_records(deck(name)))[3:]
    serial, mhz = 0, None
    events, layout = [], list(lines)
    names, ports, feed, wave, asymmetry = [], (), None, None, None

    def event(kind, **fields):
        valid = ("TL",) if kind == "ordinal_stop" else ("RP", "XQ")
        if mhz is None or not serial or controls[serial - 1][0] not in valid:
            raise ValueError("missing trigger or frequency")
        events.append(dict(card=serial, event=kind, mhz=mhz, **fields))

    def table(index, kind):
        return reports._table(lines, index + 1, kind, layout)[1]

    for i, raw in enumerate(lines):
        line = raw.strip()
        if line.startswith("***** DATA CARD NO."):
            if serial >= len(controls) or names or ports or feed or wave or asymmetry:
                raise ValueError("unexpected control or incomplete solution")
            serial += 1
            _echo(raw, serial, controls[serial - 1])
        elif line.startswith("FREQUENCY="):
            mhz = reports._value(line.split()[1])
            event("frequency")
        elif line.startswith("FILL="):
            if not reports.TIMERS.fullmatch(raw):
                raise ValueError("incomplete factorization record")
            event("matrix")
        elif line.startswith("PLANE WAVE"):
            wave = tuple(map(float, re.findall(r"=\s*(-?\d+\.\d+)", line)))
            if wave not in ((50, 30, 10, 0), (70, 30, 10, 0)) or "TYPE -LINEAR" not in line:
                raise ValueError("unexpected incident wave")
        elif line.startswith("NO.   NO.   NO.   NO."):
            # Our tables have one NT and/or one line.
            names.append(_definition(lines[i + 1]))
        elif line.startswith("MAXIMUM RELATIVE ASYMMETRY"):
            a = line.split()
            rms = lines[i + 1].strip()
            if not rms.startswith("RMS RELATIVE ASYMMETRY IS"):
                raise ValueError("missing RMS")
            asymmetry = [
                reports._value(a[-6]),
                int(a[-3]),
                int(a[-1]),
                reports._value(rms.split()[-1]),
            ]
        elif line == "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -":
            ports = table(i, "feed")
        elif line == "- - - ANTENNA INPUT PARAMETERS - - -":
            (feed,) = table(i, "feed")
        elif line == "- - - CURRENTS AND LOCATION - - -":
            event("solve", **_solve(table(i, "current"), names, ports, feed, wave, asymmetry))
            names, ports, feed, wave, asymmetry = [], (), None, None, None
        elif line == "- - - POWER BUDGET - - -":
            solve = events[-1]
            if (
                (solve["event"], solve["card"]) != ("solve", serial)
                or not solve["feed"]
                or "power" in solve
            ):
                raise ValueError("power without driven solution")
            solve["power"] = [x for (x,) in table(i, "power")]
        elif line == "- - - RADIATION PATTERNS - - -":
            event("pattern", **_pattern(table(i, "RP")))
        elif line == ORDINAL_STOP:
            event("ordinal_stop")
    solves = [e for e in events if e["event"] == "solve"]
    if not solves or any(bool(e["feed"]) != ("power" in e) for e in solves):
        raise ValueError("missing solution or budget")
    if serial != (4 if stopped else len(controls)) or stopped != (name == "stop"):
        raise ValueError("unexpected termination")
    return {"outcome": "ordinal_stop" if stopped else "complete", "events": events}
