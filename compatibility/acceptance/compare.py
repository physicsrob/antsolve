"""Apply criteria.md and the network pivot diagnostic extension to independent reads."""

from dataclasses import dataclass, field
from decimal import Decimal
import math
import re

import numpy as np

from .. import coupling_reports, ground_wave_reports, impedance_reports, normalized_reports, reports
from .. import terrain_reports
from ..surface_reports import formats_match as surface_formats_match, read_report
from . import coverage, effects


@dataclass(frozen=True)
class Worst:
    """Worst normalized discrepancy for one observable, in physical units."""

    error: float
    limit: float
    location: str
    violations: int


@dataclass(frozen=True)
class Comparison:
    behavior: bool | None
    numerical: bool | None
    layout: bool | None
    note: str = ""
    printed_fields: int | None = None
    different_fields: int | None = None
    changed_gain_floors: int | None = None
    worst: dict[str, Worst] = field(default_factory=dict)
    effects: bool | None = None

    @property
    def passed(self):
        return all((self.behavior, self.numerical, self.layout)) and self.effects is not False


# The reader checks widths and column boundaries. Check the spelling of data
# inside those boundaries too. Positive digits denote F and negative digits E.
_FORMATS = {
    "segment": (0, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0),
    "feed": (0, 0) + (-5,) * 9,
    "current": (0, 0, 4, 4, 4, 5, -4, -4, -4, 3),
    "NE": (4, 4, 4, -4, 2, -4, 2, -4, 2),
    "RP": (2, 2, 2, 2, 2, 5, 2, None, -5, 2, -5, 2),
}
_FORMATS["charge"] = _FORMATS["current"]
_FORMATS["NH"] = _FORMATS["NE"]
_FIELD = {
    0: re.compile(r" *-?\d+"),
    None: re.compile(r"  (?:LEFT  |RIGHT |LINEAR|      )"),
    **{n: re.compile(rf" *-?\d+\.\d{{{n}}}") for n in range(2, 6)},
    **{-n: re.compile(rf" *-?\d\.\d{{{n}}}E[+-]\d\d") for n in (4, 5, 6)},
}
_SCALARS = {
    "complex dielectric constant": (reports.SOIL, (-5, -5)),
    "range": (reports.RANGE, (-6,)),
    "range factor": (reports.RANGE_FACTOR, (-5, 2)),
    "average": (reports.AVERAGE, (-5, 4)),
    "total timing": (reports.TRAILER, (3,)),
}
_DISK_TIME = re.compile(r" CP TIME TAKEN FOR FACTORIZATION = +\d\.\d{5}E[+-]\d\d")


def _formats_match(kind, line):
    if kind == "feed_discontinuity":
        return line[6:8] == " *" and _formats_match("feed", line[:6] + "  " + line[8:])
    if kind in ("impedance_reference", "impedance"):
        return impedance_reports.formats_match(kind, line)
    if kind in ("normalization", "normalized"):
        return normalized_reports.formats_match(kind, line)
    if kind == "ground_wave":
        return ground_wave_reports.formats_match(kind, line)
    if kind == "coupling":
        return coupling_reports.formats_match(kind, line)
    if kind in ("patch", "patch_current", "suppressed_patch"):
        return surface_formats_match(kind, line)
    if kind in _SCALARS:
        pattern, spec = _SCALARS[kind]
        match = pattern.fullmatch(line)
        return match and all(
            _FIELD[n].fullmatch(value) for n, value in zip(spec, match.groups(), strict=True)
        )
    if kind in ("frequency", "wavelength", "power"):
        digits = 2 if line.endswith(" PERCENT") else -4
        return _FIELD[digits].fullmatch(line.partition("=")[2].rsplit(" ", 1)[0])
    if kind == "matrix timing":
        match = reports.TIMERS.fullmatch(line)
        return match and all(_FIELD[3].fullmatch(match[i]) for i in (1, 3))
    if kind in ("TL", "NT"):
        return all(_FIELD[0].fullmatch(line, i, i + 6) for i in range(3, 27, 6)) and all(
            _FIELD[-4].fullmatch(line, i, i + 14) for i in range(28, 112, 14)
        )
    if kind not in _FORMATS:
        return True
    ends, fmt = reports.CUTS[kind], _FORMATS[kind]
    if kind in ("NE", "NH") and len(line) == 122:
        ends, fmt = ends + (122,), fmt + (-4,)
    return all(
        _FIELD[n].fullmatch(line, start, end)
        for start, end, n in zip((0, *ends[:-1]), ends, fmt, strict=True)
    )


def _layout(ref, got, text):
    lines = text.splitlines()
    for i, (a, b) in enumerate(zip(ref.layout, got.layout)):
        if a != b:
            if isinstance(a, str) and isinstance(b, str):
                if _DISK_TIME.fullmatch(a) and _DISK_TIME.fullmatch(b):
                    continue
            return f"layout at line {i + 1}, expected {str(a)[:100]!r}, got {str(b)[:100]!r}"
        if isinstance(b, tuple) and not _formats_match(b[0], lines[i]):
            return f"{b[0]} formatting at line {i + 1}"
    if len(ref.layout) != len(got.layout):
        return "listing length differs"
    return ""


def _angle(x, y, period=360):
    return abs((x - y + period / 2) % period - period / 2)


def _identity(kind, a, b):
    """a is the candidate and b is the reference. Both are row-major tables."""
    # Check the domain of the printed representation before reconstructing
    # phasors or masking weak components. A negative magnitude offset by half
    # a turn is the same phasor but not a valid NEC-2 magnitude column.
    magnitudes = {
        "patch_current": (4, 6),
        "current": (8,),
        "charge": (8,),
        "ground_wave": (3, 5, 7),
        "NE": (3, 5, 7),
        "NH": (3, 5, 7),
        "RP": (8, 10),
    }
    if kind in magnitudes and np.any(a[:, magnitudes[kind]] < 0):
        return "negative printed magnitude"
    if kind == "RP":
        db = a[:, 2:5]
        if np.any((db < -200.0) & (db != -999.99)):
            return "invalid gain floor code"
        if np.any((a[:, 5] < 0) | (a[:, 5] > 1)):
            return "invalid axial ratio"
    columns = {
        "segment": [0, 8, 9, 10, 11],
        "patch": [0],
        "patch_current": [0],
        "impedance_reference": slice(1),
        "impedance": slice(1),
        "receiving": [0, 1, 4, 5, 6, 7],
        "receive_reference": slice(1),
        "receive_normalized": [0, 1, 4, 5, 6],
        "asymmetry": slice(2),
        "network_pivot": slice(1),
        "normalization": slice(1),
        "normalized": slice(2),
        "feed": slice(4),
        "coupling": slice(6),
        "incident": slice(None),
        "terminal": slice(2),
        "NT": slice(None),
        "TL": [0, 1, 2, 3, 4, 6, 7, 8, 9, 10],
        "current": slice(2),
        "charge": slice(2),
        "RP": slice(2),
        "ground_wave": slice(3),
        "NE": slice(3),
        "NH": slice(3),
        "range": slice(2),
        "average": [1],
        "frequency": [0],
    }.get(kind)
    if columns is not None and not np.array_equal(a[:, columns], b[:, columns]):
        return "identity, declaration or observation differs"
    if kind == "patch":
        increments = np.array([1e-5] * 3 + [1e-4] * 3 + [1e-5] + [1e-4] * 6)
        if np.any(abs(a[:, 1:] - b[:, 1:]) > increments + 1e-12):
            return "patch centers, area or orientation differ"
    if kind == "patch_current":
        if np.any(abs(a[:, 1:4] - b[:, 1:4]) > 1e-3 + 1e-12):
            return "patch wavelength coordinates differ"
    if kind == "segment":
        if np.any(abs(a[:, [1, 2, 3, 4, 7]] - b[:, [1, 2, 3, 4, 7]]) > 1e-5 + 1e-12):
            return "segment dimensions differ"
        if np.any(_angle(a[:, 5:7], b[:, 5:7]) > 1e-5 + 1e-12):
            return "segment orientation differs"
    if kind in ("current", "charge"):
        if np.any(abs(a[:, 2:6] - b[:, 2:6]) > np.array([1e-4, 1e-4, 1e-4, 1e-5]) + 1e-12):
            return "wavelength coordinates differ"
    if kind == "TL":
        length = abs(b[:, 5])
        digit = 10 ** (np.floor(np.log10(np.where(length > 0, length, 1))) - 4)
        if np.any(abs(a[:, 5] - b[:, 5]) > np.where(length > 0, digit * (1 + 1e-12), 0)):
            return "line length differs"
    return ""


def _pairs(ref, got):
    if ref.controls != got.controls:
        raise ValueError("echoed controls differ")
    if ref.near_replacements != got.near_replacements:
        raise ValueError("near-field replacements differ")
    if len(ref.tables) != len(got.tables):
        raise ValueError("section count differs")
    for x, y in zip(got.tables, ref.tables, strict=True):
        if x.identity != y.identity:
            raise ValueError(f"section order or trigger, expected {y.identity}, got {x.identity}")
        a, b = np.asarray(x.rows, dtype=float), np.asarray(y.rows, dtype=float)
        if a.shape != b.shape:
            raise ValueError(f"row or column count differs at {y.identity}")
        if not y.rows:
            # Suppressed samples have already been checked for identity,
            # empty shape and headings. Their separate average still scores.
            continue
        problem = _identity(y.kind, a, b)
        if problem:
            raise ValueError(f"{problem} at {y.identity}")
        yield y, a, b


def _phasor(x, i):
    return x[:, i] * np.exp(1j * np.deg2rad(x[:, i + 1]))


def _rect(x, i):
    return x[:, i] + 1j * x[:, i + 1]


def _score_table(worst, table, a, b):
    """Retain one worst case per observable, but test every row."""
    kind = table.kind

    def measure(label, errors, limits, mask=True):
        errors, limits, mask = np.broadcast_arrays(errors, limits, mask)
        if not np.any(mask):
            return
        ratios = np.where(mask, errors / limits, 0)
        if not np.all(np.isfinite(ratios)):
            raise ValueError("nonfinite discrepancy")
        idx = int(np.argmax(np.where(mask, ratios, -1)))
        failures = int(np.count_nonzero(ratios > 1 + 1e-10))
        old = worst.get(label)
        if old:
            failures += old.violations
        if old and old.error / old.limit >= ratios.flat[idx]:
            worst[label] = Worst(old.error, old.limit, old.location, failures)
        else:
            location = f"{table.identity} row {idx // math.prod(errors.shape[1:]) + 1}"
            worst[label] = Worst(
                float(errors.flat[idx]), float(limits.flat[idx]), location, failures
            )

    def relative(label, x, y, rate, floor, *, table_floor=False):
        if table_floor:
            floor = max(floor, 1e-6 * float(abs(y).max()))
        measure(label, abs(x - y), np.maximum(floor, rate * abs(y)))

    if kind in ("segment", "patch", "incident", "NT", "TL"):
        return  # All columns were checked by _identity.
    if kind in ("feed", "terminal"):
        fields = ((4, "current_A", 1e-9), (6, "impedance_ohm", 1e-3), (8, "admittance_S", 1e-9))
        if kind == "terminal":
            fields += ((2, "voltage_V", 1e-9),)
        for i, name, floor in fields:
            relative(f"{kind}_{name}", _rect(a, i), _rect(b, i), 1.1e-4, floor)
        relative(f"{kind}_power_W", a[:, 10], b[:, 10], 1.1e-4, 1e-9)
    elif kind == "impedance_reference":
        relative("impedance_reference_ohm", a[:, 1], b[:, 1], 1.1e-4, 1e-3)
    elif kind == "impedance":
        for pos, label, floor in ((1, "sweep_Z_ohm", 1e-3), (5, "sweep_normalized_Z", 1e-9)):
            relative(label, _rect(a, pos), _rect(b, pos), 1.1e-4, floor)
            relative(
                label + "_polar",
                _phasor(a, pos + 2),
                _phasor(b, pos + 2),
                1.1e-4 + math.radians(0.01),
                floor,
            )
    elif kind == "receiving":
        relative(
            "receive_current_A",
            _phasor(a, 2),
            _phasor(b, 2),
            1.1e-4 + math.radians(0.01),
            1e-12,
            table_floor=True,
        )
    elif kind == "receive_reference":
        relative("receive_factor_A", a[:, 1], b[:, 1], 1.1e-4, 1e-12)
    elif kind == "receive_normalized":
        relative("receive_magnitude", a[:, 3], b[:, 3], 1.1e-4, 1e-6)
        measure("receive_dB", abs(a[:, 2] - b[:, 2]), 0.02, np.maximum(a[:, 3], b[:, 3]) >= 0.001)
    elif kind == "asymmetry":
        relative("maximum_asymmetry", a[:, 2], b[:, 2], 0.002, 1e-10)
        relative("rms_asymmetry", a[:, 3], b[:, 3], 0.002, 1e-10)
    elif kind == "network_pivot":
        # Compare the printed decimals before conversion to binary discrepancy
        # units. Subtracting the floats can turn one exact increment into more.
        reference = [Decimal(f"{v:.8E}") for v in b[:, 1]]
        errors = [
            float(abs(Decimal(f"{v:.8E}") - r)) for v, r in zip(a[:, 1], reference, strict=True)
        ]
        limits = [float(Decimal(1).scaleb(r.as_tuple().exponent)) for r in reference]
        measure("network_pivot", errors, limits)
    elif kind in ("normalization", "normalized"):
        measure(kind + "_dB", abs(a[:, -1] - b[:, -1]), 0.02)
    elif kind == "coupling":
        measure("coupling_dB", abs(a[:, 6] - b[:, 6]), 0.011)
        relative("coupling_load_ohm", _rect(a, 7), _rect(b, 7), 1.1e-4, 1e-3)
        relative("coupling_input_ohm", _rect(a, 9), _rect(b, 9), 1.1e-4, 1e-3)
    elif kind in ("current", "charge"):
        floor = 1e-12 if kind == "current" else 1e-21
        relative(kind, _rect(a, 6), _rect(b, 6), 1.1e-4, floor, table_floor=True)
        relative(
            kind + "_polar",
            _phasor(a, 8),
            _phasor(b, 8),
            1.1e-4 + math.radians(0.001),
            floor,
            table_floor=True,
        )
    elif kind == "patch_current":
        for name, reader, indices, rate in (
            ("patch_tangential_A_m", _phasor, (4, 6), 1.1e-4 + math.radians(0.01)),
            ("patch_cartesian_A_m", _rect, (8, 10, 12), 0.01001),
        ):
            x, y = (np.column_stack([reader(z, i) for i in indices]) for z in (a, b))
            relative(name, x, y, rate, 1e-12, table_floor=True)
    elif kind == "power":
        relative("budget_W", a[:4, 0], b[:4, 0], 2e-4, 1e-9, table_floor=True)
        measure("efficiency_points", abs(a[4, 0] - b[4, 0]), 0.02)
    elif kind == "frequency":
        relative("wavelength_m", a[:, 1], b[:, 1], 1e-4, 0)
    elif kind == "soil":
        relative("dielectric_constant", _rect(a, 0), _rect(b, 0), 1.1e-4, 1e-9)
    elif kind == "range":
        measure("range_phase_deg", _angle(a[:, 2], b[:, 2]), 0.02)
    elif kind == "average":
        relative("average_gain", a[:, 0], b[:, 0], 1.1e-4, 1e-9)
    elif kind in ("NE", "NH", "RP", "ground_wave"):
        indexes = (8, 10) if kind == "RP" else (3, 5, 7)
        rate = (1.1e-4 if kind == "RP" else 2e-4) + math.radians(0.01)
        floor = 1e-15 if kind == "NH" else 1e-12
        x, y = (np.column_stack([_phasor(v, c) for c in indexes]) for v in (a, b))
        relative(kind + "_field", x, y, rate, floor, table_floor=True)
        if kind in ("NE", "NH") and a.shape[1] == 10:
            relative(kind + "_peak", a[:, 9], b[:, 9], 2e-4, floor, table_floor=True)
        if kind == "RP":
            cutoff = b[:, 4].max() - 60
            for i, name in enumerate(("first", "second", "total"), 2):
                higher = np.maximum(a[:, i], b[:, i])
                resolved = (higher > -999.99) & (higher >= cutoff)
                measure(name + "_gain_dB", abs(a[:, i] - b[:, i]), 0.02, resolved)
            # The last mask is total gain. An ellipse has no stable tilt at a circle.
            measure("axial_ratio", abs(a[:, 5] - b[:, 5]), 0.0002, resolved)
            measure("tilt_deg", _angle(a[:, 6], b[:, 6], 180), 0.02, resolved & (b[:, 5] < 0.999))
            ambiguous = (
                (np.maximum(a[:, 5], b[:, 5]) <= 2e-5)
                & ((a[:, 7] == 2) | (b[:, 7] == 2))
                & (a[:, 7] != 0)
                & (b[:, 7] != 0)
            )
            measure("sense", (a[:, 7] != b[:, 7]).astype(float), 0.5, resolved & ~ambiguous)
    else:
        raise ValueError(f"no criteria for {kind}")


def compare(
    reference_text,
    candidate_text,
    *,
    reader=read_report,
    reference_files=None,
    candidate_files=None,
    deck=None,
):
    """Compare two complete listings, reference first. None denotes unverified."""
    try:
        ref = reader(reference_text)
    except ValueError as exc:
        return Comparison(None, None, None, f"reference reader: {exc}")
    try:
        needed = effects.required(ref, deck)
        if needed - (reference_files or {}).keys():
            return Comparison(
                None, None, None, "unverified file request " + ", ".join(sorted(needed))
            )
    except ValueError as exc:
        return Comparison(None, None, None, f"reference files: {exc}")
    # A literal match on an unsupported diagnostic is not numerical evidence.
    receiving_jobs = {t.job for t in ref.tables if t.kind == "receiving"}
    incident_jobs = {t.job for t in ref.tables if t.kind == "incident"} | receiving_jobs
    sweep_jobs = {t.job for t in ref.tables if t.kind == "impedance"}
    cylindrical = {(t.job, t.card_number) for t in ref.tables if t.kind == "ground_wave"}
    normalized = {(t.job, t.card_number) for t in ref.tables if t.kind == "normalized"}
    diagnostic_jobs = {t.job for t in ref.tables if t.kind == "asymmetry"}
    # An isolated source with no network has no admittance pair. In
    # particular, a missing diagnostic on a network must still fail.
    isolated = {t.job for t in ref.tables if t.kind == "feed" and len(t.rows) == 1}
    isolated -= {
        t.job
        for t in ref.tables
        if t.kind in ("terminal", "patch") or (t.kind == "feed" and len(t.rows) != 1)
    }
    isolated -= {job for job, _, code, *_ in ref.controls if code in ("NT", "TL")}
    diagnostic_jobs.update(isolated)
    terrain = (
        terrain_reports.verified(ref)
        if any(code == "RP" and ints[0] >= 2 for _, _, code, ints, _ in ref.controls)
        else set()
    )
    for job, number, code, integers, _ in ref.controls:
        kind, _, _, option = integers
        far = kind == 0 or (job, number, kind) in terrain
        if (
            (
                code == "RP"
                and not (
                    (far and option in (0, 1, 2, 10, 11, 12, 1000, 1001, 1002, 1010, 1011, 1012))
                    or (far and (job, number) in normalized)
                    or (kind == 1 and option == 0 and (job, number) in cylindrical)
                )
            )
            or (
                code == "EX"
                and (
                    (
                        option
                        and not (
                            (option == 10 and kind == 0 and job in diagnostic_jobs)
                            or (option == 1 and kind in (0, 5) and job in sweep_jobs)
                            or (
                                option == 1
                                and kind == 0
                                and impedance_reports.verified_single(ref, deck)
                            )
                        )
                    )
                    or kind not in (0, 1, 2, 3, 5)
                    or (kind in (1, 2, 3) and job not in incident_jobs)
                )
            )
            or (
                code in ("PT", "PQ")
                and kind not in (-2, -1, 0)
                and not (code == "PT" and kind == 2 and job in receiving_jobs)
            )
        ):
            return Comparison(
                None, None, None, f"unverified reference request {code} {kind} (I4={option})"
            )
    try:
        coverage.validate(ref, deck)
    except ValueError as exc:
        return Comparison(None, None, None, f"reference completeness: {exc}")
    patch_jobs = {t.job for t in ref.tables if t.kind == "patch"}
    covered = {t.job for t in ref.tables if t.kind == "patch_current"}
    covered.update(ref.geometry_only_jobs)
    covered.update(j for j, _, code, *_ in ref.controls if code == "WG")
    if (
        sum(
            isinstance(line, str) and line.strip() == "- - - SURFACE PATCH DATA - - -"
            for line in ref.layout
        )
        > len(patch_jobs)
        or patch_jobs - covered
    ):
        return Comparison(None, None, None, "surface data unverified")
    try:
        got = reader(candidate_text)
    except ValueError as exc:
        return Comparison(None, None, False, f"candidate reader: {exc}")
    problem = _layout(ref, got, candidate_text)
    try:
        pairs = list(_pairs(ref, got))
    except ValueError as exc:
        note = " | ".join(filter(None, (str(exc), problem)))
        return Comparison(False, None, not problem, note)
    fields = changed = floors = 0
    worst = {}
    for table, a, b in pairs:
        fields += b.size
        changed += int(np.count_nonzero(a != b))
        if table.kind == "RP":
            floors += int(np.count_nonzero((a[:, 2:5] == -999.99) != (b[:, 2:5] == -999.99)))
        _score_table(worst, table, a, b)
    failed = sorted(name for name, result in worst.items() if result.violations)
    file_problem = ""
    try:
        effects.check(
            reference_files or {},
            candidate_files or {},
            reference_text=reference_text,
            candidate_text=candidate_text,
            deck=deck,
        )
    except ValueError as exc:
        file_problem = f"external file: {exc}"
    note = " | ".join(filter(None, (problem, ", ".join(failed), file_problem)))
    return Comparison(
        not file_problem,
        not failed,
        not problem,
        note,
        fields,
        changed,
        floors,
        worst,
        not file_problem,
    )
