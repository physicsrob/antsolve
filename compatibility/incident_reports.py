"""Read the ordinary plane-wave listing in the independent acceptance reader.

Each new incident angle has its own excitation line and currents. Its
observation angles belong to RP and are independent of the EX angle grid.
"""

import math
import re

from . import reports

_WAVE = re.compile(
    r"    PLANE WAVE    THETA=(.{7}) DEG,  PHI=(.{7}) DEG,  ETA=(.{7})"
    r" DEG,  TYPE -(LINEAR|RIGHT |LEFT  )=  AXIAL RATIO=(.{6})"
)
_POLARIZATION = {"LINEAR": 1, "RIGHT ": 2, "LEFT  ": 3}
_SEGMENTS = re.compile(
    r"   TOTAL SEGMENTS USED=(.{5})     NO. SEG. IN A SYMMETRIC CELL=(.{5})     SYMMETRY FLAG=(.{3})"
)


def section(lines, i, layout, identity):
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


def _grid(code, ints, values, rows):
    counts = ints[1:3] if code == "RP" else ints[1:]
    axes = len(counts)
    mode = ints[0]
    spherical = code in ("NE", "NH") and mode == 1
    if mode and not spherical and not (code == "RP" and 2 <= mode <= 6):
        raise ValueError(f"unsupported incident {code} mode")
    if code == "RP" and ints[3] % 10 == 2 and min(counts) > 1 and not rows:
        return
    if min(counts) < (1 if code == "RP" else 0) or math.prod(counts) != len(rows):
        raise ValueError(f"unsupported or incomplete incident {code} grid")
    half_increment = 0.005 if code == "RP" else 0.00005
    for index, row in enumerate(rows):
        points = []
        for axis, n in enumerate(counts):
            points.append(values[axis] + index % n * values[axis + axes])
            index //= n
        if spherical:
            radius, phi, theta = points
            phi, theta = math.radians(phi), math.radians(theta)
            rho = radius * math.sin(theta)
            points = (rho * math.cos(phi), rho * math.sin(phi), radius * math.cos(theta))
        for axis, point in enumerate(points):
            if abs(row[axis] - point) > half_increment + 1e-10:
                raise ValueError(f"out-of-order incident {code} grid")


def _incidence(row, wave, mode, nt, index):
    theta = wave[0] + index % nt * wave[3]
    phi = wave[1] + index // nt * wave[4]
    expected = (theta, phi, wave[2], mode, wave[5])
    if any(
        abs(x - y) > tol + 1e-10
        for x, y, tol in zip(row, expected, (0.005, 0.005, 0.005, 0, 0.0005), strict=True)
    ):
        raise ValueError("plane wave differs from echoed EX")


def _currents(rows, segments):
    if len(rows) != len(segments) or any(
        c[:2] != (s[0], s[-1]) for c, s in zip(rows, segments, strict=True)
    ):
        raise ValueError("incomplete or reordered incident wire currents")


def ordinary_xq(tables, wave, segments):
    """Check the ordinary XQ that can precede or follow a PT 2 sweep."""
    (mode, nt, nphi, option), values = wave
    kinds = tuple(t.kind for t in tables)
    if (
        option
        or min(nt, nphi) < 1
        or 2 * nt * nphi > len(kinds)
        or kinds[-2 * nt * nphi :] != ("incident", "current") * (nt * nphi)
        or kinds[: -2 * nt * nphi] not in ((), ("frequency",), ("soil",), ("frequency", "soil"))
    ):
        raise ValueError("incomplete or misplaced incident XQ")
    rows = tables[-2 * nt * nphi :]
    for i in range(nt * nphi):
        (row,) = rows[2 * i].rows
        _incidence(row, values, mode, nt, i)
        _currents(rows[2 * i + 1].rows, segments)


def _job(controls, tables, n, m):
    """Check frequency, EX angle and observation order against the echoed controls."""

    def take(kind, serial=0, trigger="GE"):
        table = next(tables, None)
        if not table or (table.kind, table.card_number, table.trigger) != (kind, serial, trigger):
            raise ValueError(f"missing or out-of-order incident {kind} table")
        return table.rows

    segments = take("segment") if n else ()
    if len(segments) != n or any(r[0] != i for i, r in enumerate(segments, 1)):
        raise ValueError("incomplete incident segment table")
    if m:
        take("patch")
    if not n and not m:
        raise ValueError("empty incident geometry")

    wave = frequency = voltage = None
    spacing, count, step = 0, 1, 0.0
    first = True
    pending = finite_ground = False
    for _, serial, code, ints, values in controls:
        if code == "FR":
            spacing, count = ints[:2]
            if frequency is not None or spacing not in (0, 1) or count < 1:
                raise ValueError("unsupported incident frequency sweep")
            frequency, step = values[:2]
        elif code == "GD":
            if any(ints + values[4:]):
                raise ValueError("invalid incident GD declaration")
        elif code == "GN":
            if ints[0] not in (0, 1):
                raise ValueError("unsupported incident ground")
            finite_ground = ints[0] == 0
            pending = True
        elif code == "EX":
            mode, nt, nphi, _ = ints
            if mode == 0 and not (pending or first or m) and count == 1 and n:
                # A closed incident group may be followed by an ordinary
                # voltage drive using the same matrix and frequency.
                eligible = [s for s in segments if not nt or s[-1] == nt]
                if not 1 <= nphi <= len(eligible) or ints[3]:
                    raise ValueError("invalid voltage drive after incident wave")
                target = eligible[nphi - 1]
                voltage = (target[-1], target[0])
                wave = None
                pending = True
                continue
            if mode not in (1, 2, 3) or min(nt, nphi) < 1:
                raise ValueError("unsupported incident excitation")
            wave = values
            pending = True
        elif code == "RP" and voltage:
            if not pending or wave is not None or values[4]:
                raise ValueError("unsupported voltage observation after incident wave")
            (port,) = take("feed", serial, code)
            if port[:2] != voltage:
                raise ValueError("wrong voltage drive after incident wave")
            _currents(take("current", serial, code), segments)
            take("power", serial, code)
            _grid(code, ints, values, take(code, serial, code))
            if ints[3] % 10 and min(ints[1:3]) > 1:
                take("average", serial, code)
            if ints[3] // 100 % 10:
                take("normalization", serial, code)
                take("normalized", serial, code)
            pending = False
        elif code == "XQ" and not pending and not any(ints + values):
            continue
        elif code in ("NE", "NH", "RP", "XQ"):
            if code == "XQ" and any(ints + values):
                raise ValueError("unsupported incident XQ cut")
            if wave is None:
                raise ValueError("missing incident excitation")
            if frequency is None:
                # MAIN defaults to a single one-metre wavelength without FR.
                frequency = 299.8
            # NEC returns to the card reader after NFPAT, before advancing
            # the EX loop. Both RP and plain XQ can complete an angle sweep.
            if nt * nphi > 1 and (code not in ("RP", "XQ") or not pending):
                raise ValueError("unsupported incident sweep reuse or near request")
            if count > 1 and (code != "RP" or not first):
                raise ValueError("unsupported incident frequency sweep trigger")
            # FR encloses the EX loop. Single-frequency observation reuse can
            # skip the frequency header and, for the same wave, the currents.
            expected = frequency
            for _ in range(count):
                if first:
                    ((mhz, _),) = take("frequency", serial, code)
                    if not math.isclose(mhz, expected, rel_tol=5.5e-5):
                        raise ValueError("inconsistent incident frequency")
                    expected = expected * step if spacing else expected + step
                if finite_ground:
                    take("soil", serial, code)
                for index in range(nt * nphi if pending else 1):
                    if pending:
                        (row,) = take("incident", serial, code)
                        _incidence(row, wave, mode, nt, index)
                        if n:
                            _currents(take("current", serial, code), segments)
                        if m:
                            take("patch_current", serial, code)
                    if code != "XQ":
                        _grid(code, ints, values, take(code, serial, code))
                        if code == "RP" and ints[3] % 10 and min(ints[1:3]) > 1:
                            take("average", serial, code)
            first = finite_ground = pending = False
        elif code not in ("NX", "EN"):
            raise ValueError(f"unsupported incident control {code}")
    if first or pending or next(tables, None) is not None:
        raise ValueError("missing or extra incident solution")


def validate(report, patch_counts, *, receiving_jobs=()):
    """Only incident jobs use the additional plane-wave checks."""
    jobs = {t.job for t in report.tables if t.kind == "incident"}
    jobs.update(
        job for job, _, code, ints, _ in report.controls if code == "EX" and ints[0] in (1, 2, 3)
    )
    jobs.difference_update(receiving_jobs)
    jobs.difference_update(report.geometry_only_jobs)
    if not jobs:
        return
    counts = [
        reports._integer(match[1])
        for line in report.layout
        if isinstance(line, str) and (match := _SEGMENTS.fullmatch(line))
    ]
    if len(counts) != report.controls[-1][0]:
        raise ValueError("missing incident segment count")
    for job in sorted(jobs):
        controls = (r for r in report.controls if r[0] == job)
        tables = (t for t in report.tables if t.job == job)
        _job(controls, tables, counts[job - 1], patch_counts.get(job, 0))
