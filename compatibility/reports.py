"""Independently read selected NEC-2D/NEC-81 report sections for differential tests.

This module has no dependency on the input interpreter, candidate writer or solver.
Compare identities before scoring values. For supported wire reports retain
all remaining lines, including spacing, as a layout check. The executable
name and measured CPU times are deliberately variable.
"""

from dataclasses import dataclass
import math
import re

import numpy as np


@dataclass(frozen=True)
class Table:
    job: int
    card_number: int
    trigger: str
    frequency_mhz: float
    kind: str
    width: int
    rows: tuple
    labels: tuple = ()

    @property
    def identity(self):
        return self.job, self.card_number, self.trigger, self.frequency_mhz, self.kind


@dataclass(frozen=True)
class Report:
    controls: tuple
    tables: tuple
    near_replacements: tuple
    layout: tuple

    @property
    def geometry_only_jobs(self):
        """Return jobs whose controls never trigger a calculation."""
        models = {t.job for t in self.tables if t.kind in ("segment", "patch")}
        sweep = False
        for job, _, code, ints, _ in self.controls:
            if code == "FR":
                sweep = ints[1] > 1
            elif code == "NX":
                sweep = False
            elif code in ("XQ", "RP", "WG") or (code in ("NE", "NH") and not sweep):
                # MAIN 33 defers NE/NH during a sweep. EN or NX may then
                # discard the request. An actual trigger rules out this
                # classification permanently, even if a later FR intervenes.
                models.discard(job)
        return models

    def segment_counts(self):
        return [
            _integer(match[1])
            for line in self.layout
            if isinstance(line, str) and (match := SEGMENTS.fullmatch(line))
        ]


NAMES = {
    "ANTENNA INPUT PARAMETERS": "feed",
    "CURRENTS AND LOCATION": "current",
    "CHARGE DENSITIES": "charge",
    "NEAR ELECTRIC FIELDS": "NE",
    "NEAR MAGNETIC FIELDS": "NH",
    "RADIATION PATTERNS": "RP",
    "POWER BUDGET": "power",
}
POWER = ("INPUT POWER", "RADIATED POWER", "STRUCTURE LOSS", "NETWORK LOSS", "EFFICIENCY")
# End positions in the wire-voltage report layouts, counted from one.
CUTS = {
    "segment": (6, 16, 26, 36, 46, 57, 67, 77, 83, 88, 93, 100),
    "feed": (6, 12, 24, 36, 48, 60, 72, 84, 96, 108, 120),
    "current": (6, 11, 20, 29, 38, 47, 60, 72, 84, 93),
    "RP": (8, 17, 28, 36, 44, 55, 64, 72, 87, 96, 111, 120),
    "NE": (13, 24, 35, 50, 59, 73, 82, 96, 105),
}
CUTS["charge"] = CUTS["current"]
CUTS["NH"] = CUTS["NE"]
ECHO = re.compile(r" \*{5} DATA CARD NO\.(.{3})   ([A-Z]{2}) (.{3})(.{18})(.{78})")
HEADING = re.compile(r"^\s*-\s*-\s*-\s*([A-Z ]+?)\s*-\s*-\s*-\s*$")
NORMALIZED_GAIN = re.compile(r" *- - - - (NORMALIZED GAIN) - - - - *")
PATCH_CURRENTS = re.compile(r" *- - - - (SURFACE PATCH CURRENTS) - - - - *")
NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EDed][+-]?\d+)?")
INTEGER = re.compile(r" *[+-]?[0-9]+ *")
BAD_CHARACTER = re.compile(r"[^\x20-\x7e\n]")
ROW = re.compile(r"^\s*(?:[+\-]?[0-9.]|[+\-]?\*{2})")
RANGE = re.compile(r" {54}RANGE=(.{13}) METERS")
RANGE_FACTOR = re.compile(r" {54}EXP\(-JKR\)/R=(.{12}) AT PHASE(.{7}) DEGREES")
AVERAGE = re.compile(
    r"   AVERAGE POWER GAIN=(.{12})       SOLID ANGLE USED IN AVERAGING=\((.{7})\)\*PI STERADIANS\."
)
TIMERS = re.compile(r" {24}FILL=(.{9}) (SEC|MIN)\.,  FACTOR=(.{9}) \2\.")
TRAILER = re.compile(r" RUN TIME =(.{10})")
SOIL = re.compile(r" {40}COMPLEX DIELECTRIC CONSTANT=(.{12})(.{12})")
SEGMENTS = re.compile(
    r"   TOTAL SEGMENTS USED=(.{5})     NO. SEG. IN A SYMMETRIC CELL=(.{5})     SYMMETRY FLAG=(.{3})"
)


def _value(text):
    s = text.strip()
    if not NUMBER.fullmatch(s):
        raise ValueError(f"invalid field {s!r}")
    value = float(s.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError("nonfinite field")
    if value == 0 and re.search(r"[1-9]", re.split(r"[EeDd]", s, 1)[0]):
        raise ValueError("nonzero field underflowed")
    return value


def _integer(text):
    if not INTEGER.fullmatch(text):
        raise ValueError(f"invalid integer column {text!r}")
    return int(text)


def _row(line, kind):
    ends = CUTS[kind]
    if kind in ("NE", "NH") and len(line) == 122:
        # NEC-81 appends a peak field. Keep its presence visible.
        ends += (122,)
    if len(line) != ends[-1]:
        raise ValueError(f"invalid {kind} row width {len(line)}")
    fields = []
    start = 0
    for i, end in enumerate(ends):
        token, start = line[start:end], end
        if kind == "RP" and i == 7:
            if token.strip() not in ("", "LEFT", "RIGHT", "LINEAR"):
                raise ValueError("unrecognized polarization sense")
            # Sense is a categorical column. Do not confuse it with the magnitudes.
            fields.append({"": 0, "LEFT": -1, "RIGHT": 1, "LINEAR": 2}[token.strip()])
        elif kind == "segment" and (i == 0 or i >= 8):
            fields.append(_integer(token))
        elif kind in ("feed", "current", "charge") and i < 2:
            fields.append(_integer(token))
        else:
            fields.append(_value(token))
    return tuple(fields)


def _table(lines, i, kind, layout, *, allow_discontinuity=False, empty=False):
    rows, labels = [], []
    width = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip() and (rows or (empty and labels)):
            break
        if line.startswith(" ***** DATA CARD") or HEADING.fullmatch(line):
            break
        if kind == "power":
            if line.strip():
                key, sep, rest = line.partition("=")
                if not sep or len(rows) == 5 or key.strip() != POWER[len(rows)]:
                    raise ValueError("bad power row order")
                if len(key) != 57 or len(line) != (73 if len(rows) == 4 else 75):
                    raise ValueError("bad power row width")
                val, units = rest.split()
                if units != ("PERCENT" if len(rows) == 4 else "WATTS"):
                    raise ValueError("bad power units")
                rows.append((_value(val),))
                layout[i] = ("power", key, units, len(line))
        elif ROW.match(line) and not line.lstrip().startswith("- -"):
            if width and len(line) != width:
                raise ValueError("inconsistent row widths")
            width = len(line)
            if allow_discontinuity and kind == "feed" and line[6:8] == " *":
                rows.append(_row(line[:6] + "  " + line[8:], kind))
                layout[i] = ("feed_discontinuity", width)
            else:
                rows.append(_row(line, kind))
                layout[i] = (kind, width)
        elif rows:
            raise ValueError(f"unrecognized row in {kind}")
        elif line.strip():
            labels.append(line)
        i += 1
    if empty and (rows or len(labels) != 3):
        raise ValueError(f"expected only the {kind} column headings")
    if (not rows and not empty) or (kind == "power" and len(rows) != 5):
        raise ValueError(f"missing or incomplete {kind} section")
    if kind != "power" and not labels:
        raise ValueError(f"missing {kind} columns")
    return width, tuple(rows), i, tuple(labels)


def _check_deferred(report, jobs):
    """Deferred-only jobs must still contain complete geometry and warning records."""
    if not jobs:
        return
    counts = report.segment_counts()
    if len(counts) != report.controls[-1][0]:
        raise ValueError("missing segment count for deferred observation")
    sizes = {}
    for table in report.tables:
        if table.job not in jobs:
            continue
        if table.kind == "patch":
            continue  # The surface reader checks the patch counts.
        if table.kind != "segment" or table.job in sizes:
            raise ValueError("unexpected output for deferred observation")
        if any(r[0] != i for i, r in enumerate(table.rows, 1)):
            raise ValueError("out-of-order segments for deferred observation")
        sizes[table.job] = len(table.rows)
    if any(sizes.get(j, 0) != counts[j - 1] for j in jobs):
        raise ValueError("missing segments for deferred observation")
    # MAIN 209 checks IFLOW. Print controls keep the previous group open.
    previous = None
    expected = []
    for job, serial, code, *_ in report.controls:
        if job not in jobs or code in ("PT", "PQ", "PL"):
            continue
        if code in ("NE", "NH") and previous in ("NE", "NH"):
            expected.append((job, serial, code))
        previous = code
    if expected != [row for row in report.near_replacements if row[0] in jobs]:
        raise ValueError("missing or extra near-field replacement warning")


def read_report(text, *, extra_section=None, allow_incident=False, allow_discontinuity=False):
    """Associate tables with their control-card echo and most recent frequency."""
    text = text.replace("\r\n", "\n")
    if BAD_CHARACTER.search(text):
        raise ValueError("expected printable ASCII with LF or CRLF")
    lines = text.splitlines()
    layout = list(lines)
    controls, tables, near_replacements = [], [], []
    job, serial, code, freq = 1, 0, None, None
    i = 0
    trailer = in_comments = discontinuity = False
    empty_near = None
    average_only = False
    saves = set()
    while i < len(lines):
        line = lines[i]
        i += 1
        # CM/CE contents can imitate any of the report headings. Their
        # fixed-width padded rows stay literal, never code or numeric fields.
        if line == " " * 37 + "- - - - COMMENTS - - - -":
            in_comments = True
            continue
        if in_comments:
            if line == " " * 33 + "- - - STRUCTURE SPECIFICATION - - -":
                in_comments = False
            continue
        if line.startswith(" " * 36 + "NUMERICAL ELECTROMAGNETICS CODE"):
            layout[i - 1] = ("program banner",)
            continue
        if line.startswith(" " * 24 + "FILL="):
            m = TIMERS.fullmatch(line)
            if not m or min(_value(m[1]), _value(m[3])) < 0:
                raise ValueError("bad matrix timer")
            layout[i - 1] = ("matrix timing", m[2])
            continue
        if line.startswith(" RUN TIME ="):
            m = TRAILER.fullmatch(line)
            if not m or _value(m[1]) < 0 or code != "EN" or i != len(lines):
                raise ValueError("invalid runtime trailer")
            layout[i - 1] = ("total timing",)
            trailer = True
            continue
        if line.startswith(" " * 40 + "COMPLEX DIELECTRIC CONSTANT="):
            m = SOIL.fullmatch(line)
            if not m or freq is None:
                raise ValueError("invalid relative permittivity")
            tables.append(
                Table(job, serial, code, freq, "soil", len(line), ((_value(m[1]), _value(m[2])),))
            )
            layout[i - 1] = ("complex dielectric constant",)
            continue
        if line.strip() == "- - - - SEGMENTATION DATA - - - -":
            if code == "NX":
                job, serial, code, freq = job + 1, 0, None, None
            if code is not None:
                raise ValueError("unexpected segment table")
            width, rows, i, labels = _table(lines, i, "segment", layout)
            tables.append(Table(job, 0, "GE", 0.0, "segment", width, rows, labels))
            continue
        if line.startswith(" ***** DATA CARD NO."):
            m = ECHO.fullmatch(line)
            if not m or code == "EN":
                raise ValueError("bad or trailing control echo")
            if code == "NX":
                job, serial, freq = job + 1, 0, None
            serial += 1
            if _integer(m[1]) != serial:
                raise ValueError("control echo out of order")
            code = m[2]
            ints = (_integer(m[3]),) + tuple(_integer(m[4][k : k + 6]) for k in range(0, 18, 6))
            reals = tuple(_value(m[5][k : k + 13]) for k in range(0, 78, 13))
            if code in ("NX", "EX"):
                discontinuity = code == "EX" and ints[0] == 5
            if code == "NX":
                empty_near, average_only = None, False
            elif code in ("NE", "NH"):
                # With more than one frequency the last near request can
                # appear under an RP or XQ trigger.
                empty_near = code if min(ints[1:]) == 0 else None
            elif code == "RP":
                average_only = ints[3] % 10 == 2 and min(ints[1:3]) > 1
            elif code == "XQ" and ints[0]:
                average_only = False
            controls.append((job, serial, code, ints, reals))
            continue
        if line.lstrip().startswith("WHEN MULTIPLE FREQUENCIES ARE REQUESTED"):
            if (
                code not in ("NE", "NH")
                or i == len(lines)
                or lines[i].strip() != "LAST CARD READ IS USED"
            ):
                raise ValueError("invalid near-field replacement warning")
            near_replacements.append((job, serial, code))
            i += 1
            continue
        if line == " ****NUMERICAL GREEN'S FUNCTION FILE ON TAPE 20 ****":
            if code != "WG" or freq is None or (job, serial) in saves:
                raise ValueError("unexpected Green's function output")
            saves.add((job, serial))
            continue
        if line.lstrip().startswith("FREQUENCY="):
            if code not in ("RP", "XQ", "NE", "NH", "WG") or i == len(lines):
                raise ValueError("unexpected frequency header")
            if (
                i < 3
                or lines[i - 3].strip() != "- - - - - - FREQUENCY - - - - - -"
                or lines[i - 2].strip()
            ):
                raise ValueError("missing frequency title")
            if not (
                re.fullmatch(r" {36}FREQUENCY=.{11} MHZ", line)
                and re.fullmatch(r" {36}WAVELENGTH=.{11} METERS", lines[i])
            ):
                raise ValueError("missing frequency or wavelength units")
            freq = _value(line.split("=")[1][:-4])
            wave = _value(lines[i].split("=")[1][:-7])
            layout[i - 1], layout[i] = ("frequency",), ("wavelength",)
            i += 1
            if min(freq, wave) <= 0:
                raise ValueError("nonpositive frequency or wavelength")
            tables.append(Table(job, serial, code, freq, "frequency", len(line), ((freq, wave),)))
            continue
        if line.lstrip().startswith("AVERAGE POWER GAIN"):
            m = AVERAGE.fullmatch(line)
            if not m or not tables or tables[-1].identity != (job, serial, code, freq, "RP"):
                raise ValueError("malformed or out-of-order average")
            tables.append(
                Table(
                    job, serial, code, freq, "average", len(line), ((_value(m[1]), _value(m[2])),)
                )
            )
            layout[i - 1] = ("average",)
            continue
        heading = HEADING.fullmatch(line)
        if extra_section is not None and (
            title := heading or PATCH_CURRENTS.fullmatch(line) or NORMALIZED_GAIN.fullmatch(line)
        ):
            if code == "NX" and title[1] == "SURFACE PATCH DATA":
                job, serial, code, freq = job + 1, 0, None, None
            extra = extra_section(lines, i, title[1], layout, (job, serial, code, freq))
            if extra is not None:
                sections, i = extra
                tables.extend(sections)
                continue
        if not heading or heading[1] not in NAMES:
            continue
        kind = NAMES[heading[1]]
        if code not in ("RP", "XQ", "NH", "NE") or freq is None:
            raise ValueError(f"{kind} without active frequency or trigger")
        if kind == "RP":
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].lstrip().startswith("RANGE="):
                m = RANGE.fullmatch(lines[i])
                n = RANGE_FACTOR.fullmatch(lines[i + 1]) if i + 1 < len(lines) else None
                if not m or not n:
                    raise ValueError("malformed far-field range or complex factor")
                tables.append(
                    Table(
                        job,
                        serial,
                        code,
                        freq,
                        "range",
                        len(lines[i]),
                        ((_value(m[1]), _value(n[1]), _value(n[2])),),
                    )
                )
                layout[i], layout[i + 1] = ("range",), ("range factor",)
                i += 2
        first = i
        empty = (kind == "RP" and average_only) or kind == empty_near
        width, rows, i, labels = _table(
            lines, i, kind, layout, allow_discontinuity=allow_discontinuity, empty=empty
        )
        if empty and kind == "RP":
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i == len(lines) or not AVERAGE.fullmatch(lines[i]):
                raise ValueError("missing average after suppressed pattern")
        if kind == "feed" and allow_discontinuity:
            stars = layout[first:i].count(("feed_discontinuity", width))
            if stars != (len(rows) if discontinuity else 0):
                raise ValueError("discontinuity marker differs from EX")
        tables.append(Table(job, serial, code, freq, kind, width, rows, labels))
    report = Report(tuple(controls), tuple(tables), tuple(near_replacements), tuple(layout))
    solved = {
        t.job
        for t in tables
        if t.kind == "feed" or (allow_incident and t.kind in ("incident", "receiving"))
    }
    geometry = report.geometry_only_jobs
    complete = solved | {j for j, _ in saves} | geometry
    if (
        code != "EN"
        or not trailer
        or saves != {(j, n) for j, n, trigger, *_ in controls if trigger == "WG"}
        or complete != set(range(1, job + 1))
    ):
        raise ValueError("incomplete listing or unsupported excitation")
    _check_deferred(report, {j for j, _, c, *_ in controls if j in geometry and c in ("NE", "NH")})
    return report


def _phasor(table, column):
    return table[:, column] * np.exp(1j * np.deg2rad(table[:, column + 1]))


def _relative(a, b):
    denominator = float(np.linalg.norm(b))
    numerator = float(np.linalg.norm(a - b))
    if denominator == 0:
        if numerator:
            raise ValueError("relative error against zero requires an absolute comparison")
        return 0.0
    return numerator / denominator


def compare_reports(candidate, reference):
    """Compare selected table identities and return worst errors over those tables.

    A successful call means the table identities matched. It does not confer
    numerical, textual or application compatibility.
    """
    if candidate.controls != reference.controls:
        raise ValueError("different echoed control cards")
    if candidate.near_replacements != reference.near_replacements:
        raise ValueError("different near-field replacement warnings")
    if len(candidate.tables) != len(reference.tables):
        raise ValueError("different number of sections")
    errors = {"width_differences": 0, "printed_fields": 0, "different_fields": 0}
    phase_offset = None

    def worst(key, value):
        if not math.isfinite(value):
            raise ValueError(f"non-finite {key}")
        errors[key] = max(errors.get(key, 0.0), float(value))

    for x, y in zip(candidate.tables, reference.tables, strict=True):
        if x.identity != y.identity or len(x.rows) != len(y.rows):
            raise ValueError(f"wrong section, order, frequency or count at {y.identity}")
        if x.labels != y.labels:
            raise ValueError(f"different table headings or units at {y.identity}")
        errors["width_differences"] += int(x.width != y.width)
        a, b = np.asarray(x.rows), np.asarray(y.rows)
        if a.shape != b.shape:
            raise ValueError(f"missing or extra column at {y.identity}")
        if not y.rows:
            continue
        errors["printed_fields"] += a.size
        errors["different_fields"] += int(np.count_nonzero(a != b))
        keys = {"feed": 2, "current": 2, "charge": 2, "NE": 3, "NH": 3, "RP": 2}
        kind = y.kind
        k = keys.get(kind, 0)
        if k and not np.array_equal(a[:, :k], b[:, :k]):
            raise ValueError(f"wrong segment, feed or observation coordinates at {y.identity}")
        if kind == "segment":
            if not np.array_equal(a[:, [0, 8, 9, 10, 11]], b[:, [0, 8, 9, 10, 11]]):
                raise ValueError(f"different segment identity or connectivity in job {x.job}")
            worst("geometry_m", abs(a[:, [1, 2, 3, 4, 7]] - b[:, [1, 2, 3, 4, 7]]).max())
            worst("orientation_deg", abs((a[:, 5:7] - b[:, 5:7] + 180) % 360 - 180).max())
        elif kind == "frequency":
            worst("wavelength_rel", abs(a[0, 1] / b[0, 1] - 1))
        elif kind == "soil":
            worst("soil_rel", _relative(a, b))
        elif kind == "feed":
            if not np.array_equal(a[:, 2:4], b[:, 2:4]):
                raise ValueError("wrong drive voltage")
            for lo, name in ((4, "feed_current"), (6, "impedance"), (8, "admittance")):
                for av, bv in zip(a[:, lo : lo + 2], b[:, lo : lo + 2], strict=True):
                    worst(name + "_rel", _relative(av, bv))
            worst("max_port_ohm", np.linalg.norm(a[:, 6:8] - b[:, 6:8], axis=1).max())
            worst("port_power_rel", _relative(a[:, 10], b[:, 10]))
        elif kind in ("current", "charge"):
            worst(kind + "_rel", _relative(a[:, 6:8], b[:, 6:8]))
            worst(kind + "_polar_rel", _relative(_phasor(a, 8), _phasor(b, 8)))
            worst("segment_geometry_lambda", abs(a[:, 2:6] - b[:, 2:6]).max())
        elif kind == "power":
            worst("power_rel", _relative(a[:4], b[:4]))
            worst("efficiency_points", abs(a[4, 0] - b[4, 0]))
        elif kind == "range":
            if not np.array_equal(a[:, :2], b[:, :2]):
                raise ValueError(f"different observation range or factor at {y.identity}")
            phase_offset = (a[0, 2] - b[0, 2] + 180) % 360 - 180
            worst("range_phase_deg", abs(phase_offset))
        elif kind == "average":
            worst("average_gain_abs", abs(a[0, 0] - b[0, 0]))
            worst("solid_angle_pi", abs(a[0, 1] - b[0, 1]))
        else:
            cols = (8, 10) if kind == "RP" else (3, 5, 7)
            va = np.stack([_phasor(a, c) for c in cols])
            vb = np.stack([_phasor(b, c) for c in cols])
            worst(kind + "_field_rel", _relative(va, vb))
            if kind in ("NE", "NH") and a.shape[1] == b.shape[1] == 10:
                worst(kind + "_peak_rel", _relative(a[:, 9], b[:, 9]))
            if kind == "RP":
                if phase_offset is not None:
                    # This additional diagnostic removes only the difference in
                    # the two printed phase factors, never a best-fit rotation.
                    worst(
                        "RP_without_range_rel",
                        _relative(va * np.exp(-1j * np.deg2rad(phase_offset)), vb),
                    )
                    phase_offset = None
                mask = b[:, 4] >= b[:, 4].max() - 60
                worst("gain_db", abs(a[mask, 4] - b[mask, 4]).max())
                for col, label in ((2, "first_gain_db"), (3, "second_gain_db")):
                    included = b[:, col] >= b[:, 4].max() - 60
                    if np.any(included):
                        worst(label, abs(a[included, col] - b[included, col]).max())
                worst("axial", abs(a[mask, 5] - b[mask, 5]).max())
                worst("tilt_deg", abs((a[mask, 6] - b[mask, 6] + 90) % 180 - 90).max())
                worst("sense_differences", np.count_nonzero(a[mask, 7] != b[mask, 7]))
    if candidate.layout != reference.layout:
        for index, (x, y) in enumerate(zip(candidate.layout, reference.layout), 1):
            if x != y:
                raise ValueError(f"report layout at line {index}, got {x!r}, expected {y!r}")
        raise ValueError("report length differs")
    return errors
