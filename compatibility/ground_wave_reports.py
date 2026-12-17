"""Decode wire RP 1 listings independently of the candidate and its grid."""

from collections import defaultdict
import math
import re

from . import reports

COLUMNS = (
    "rho_m",
    "phi_deg",
    "z_m",
    "e_theta_V_m",
    "e_theta_deg",
    "e_phi_V_m",
    "e_phi_deg",
    "e_radial_V_m",
    "e_radial_deg",
)
_LABELS = (
    "",
    "- - - LOCATION - - - - - E(THETA) - - - - E(PHI) - - - - E(RADIAL) - -",
    "RHO PHI Z MAG PHASE MAG PHASE MAG PHASE",
    "METERS DEGREES METERS VOLTS/M DEGREES VOLTS/M DEGREES VOLTS/M DEGREES",
    "",
)
# RDPAT format 43 contains mandatory blanks even when adjacent fields fill.
_START = (3, 14, 23, 36, 49, 59, 72, 82, 95)
_END = (12, 21, 32, 47, 56, 70, 79, 93, 102)
_FIXED = re.compile(r" *-?\d+\.\d{2}")
_MAG = re.compile(r" *\d\.\d{4}E[+-]\d\d")


def _columns(line):
    if len(line) != _END[-1]:
        raise ValueError("bad ground-wave row width")
    previous = 0
    fields = []
    for start, end in zip(_START, _END, strict=True):
        if line[previous:start].strip():
            raise ValueError("missing ground-wave column separator")
        fields.append(line[start:end])
        previous = end
    return fields


def formats_match(kind, line):
    """Check the printed precision independently of the decoded numbers."""
    if kind != "ground_wave":
        raise ValueError("expected a ground-wave table")
    try:
        fields = _columns(line)
    except ValueError:
        return False
    return all(
        (_MAG if i in (3, 5, 7) else _FIXED).fullmatch(field) for i, field in enumerate(fields)
    )


def _section(lines, i, title, layout, identity):
    if title != "RADIATED FIELDS NEAR GROUND":
        return None
    if identity[2] != "RP" or identity[3] is None:
        raise ValueError("ground wave without an active RP frequency")
    labels = tuple(lines[i : i + len(_LABELS)])
    if tuple(" ".join(line.split()) for line in labels) != _LABELS:
        raise ValueError("invalid ground-wave columns or units")
    i += len(labels)
    rows = []
    while i < len(lines) and lines[i].strip():
        # A frequency sweep can end immediately before the next control echo.
        if reports.ECHO.fullmatch(lines[i]):
            break
        row = tuple(map(reports._value, _columns(lines[i])))
        if min(row[3::2]) < 0:
            raise ValueError("negative ground-wave magnitude")
        rows.append(row)
        layout[i] = ("ground_wave", len(lines[i]))
        i += 1
    if not rows:
        raise ValueError("missing ground-wave rows")
    return (reports.Table(*identity, "ground_wave", _END[-1], tuple(rows), labels),), i


def _grid(ints, values, rows):
    _, nz, nphi, option = ints
    nz, nphi = nz or 1, nphi or 1
    if option or min(nz, nphi) < 1 or nz * nphi != len(rows):
        raise ValueError("unsupported or incomplete ground-wave grid")
    z, phi, dz, dphi, rho, _ = values
    for index, row in enumerate(rows):
        # The inner loop advances height in metres, even for heights above 90.
        expected = rho, phi + (index // nz) * dphi, z + (index % nz) * dz
        if any(abs(x - y) > 0.005 + 1e-10 for x, y in zip(row[:3], expected, strict=True)):
            raise ValueError("wrong ground-wave coordinates or row order")


def validate(report):
    """Require one complete cylindrical grid per frequency of each wire RP 1."""
    requests = {
        (job, serial)
        for job, serial, code, ints, _ in report.controls
        if code == "RP" and ints[0] == 1
    }
    if not requests and not any(t.kind == "ground_wave" for t in report.tables):
        return report
    jobs = {job for job, _ in requests}
    groups = defaultdict(list)
    for table in report.tables:
        key = table.job, table.card_number
        if table.kind == "ground_wave" and key not in requests:
            raise ValueError("ground-wave table without RP 1")
        if table.job in jobs:
            if table.kind in ("patch", "incident"):
                raise ValueError("ground-wave reader requires voltage-driven wire geometry")
            groups[key].append(table)

    active_job = None
    for job, serial, code, ints, values in report.controls:
        if job not in jobs:
            continue
        if job != active_job:
            active_job, count, start, solved = job, 1, None, None
        if code == "FR":
            spacing, count = ints[:2]
            count = count or 1
            start, step = values[:2]
            if count < 1 or spacing not in (0, 1):
                raise ValueError("invalid ground-wave frequency request")
        if code in ("FR", "GN", "EX", "LD", "NT", "TL", "KH", "EK"):
            solved = None
        cylindrical = (job, serial) in requests
        headers = grids = 0
        for table in groups[job, serial]:
            if table.kind == "frequency":
                headers += 1
                solved = None
            elif table.kind == "feed":
                solved = table.frequency_mhz
            elif table.kind == "ground_wave":
                # Even a zero-step FR sweep has a fresh solve for every grid.
                if count > 1 and headers != grids + 1:
                    raise ValueError("missing or repeated ground-wave frequency header")
                if solved != table.frequency_mhz:
                    raise ValueError("ground wave without a matching feed solution")
                if start is not None:
                    if not math.isclose(solved, start, rel_tol=5.5e-5):
                        raise ValueError("ground-wave frequency differs from FR")
                    start = start * step if spacing else start + step
                _grid(ints, values, table.rows)
                grids += 1
            elif cylindrical and table.kind in ("RP", "range", "average"):
                raise ValueError("ordinary radiation table under RP 1")
        if cylindrical and (grids != count or headers > count):
            raise ValueError("missing or extra ground-wave table")
        if code in ("RP", "XQ"):
            # Subsequent RP cards reuse the final frequency until another FR.
            count, start = 1, None
    return report
