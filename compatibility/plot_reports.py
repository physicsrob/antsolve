"""Independent NEC2DX unit-8 reader for the pinned GNU text format.

Check selectors, sample order, local consistency with each listing and
unrounded physical values. No backend parser or writer is used here.
"""

import csv
import hashlib
import math
from pathlib import Path
import re

import numpy as np

from .fortran.pilot import listing_hash
from .surface_reports import read_report


def load_public(study: Path, name: str) -> bytes:
    """Authenticate a public PLTDAT file and bind it to the inventory run."""
    name = name.removeprefix("public/")
    pins = Path(__file__).parent / "contracts" / "plots.tsv"
    with pins.open(encoding="ascii") as stream:
        (pin,) = (
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["variant"] == "dx" and row["case"] == name
        )
    run = study / "models" / "dx" / name
    listing = study / "public" / "nec2dx" / "dx" / name / "case.out"
    raw = (run / "PLTDAT.NEC").read_bytes()
    if (
        pin["file"] != "PLTDAT.NEC"
        or hashlib.sha256(raw).hexdigest() != pin["plot_sha256"]
        or hashlib.sha256((run / "case.nec").read_bytes()).hexdigest() != pin["input_sha256"]
        or (run / "case.nec").read_bytes() != listing.with_name("case.nec").read_bytes()
        or (run / "nec2dx.status").read_text().strip() != "0"
        or (run / "nec2dx.stderr").read_bytes()
        or listing_hash((run / "case.out").read_text("ascii"))
        != listing_hash(listing.read_text("ascii"))
    ):
        raise ValueError(f"unverified plot source for {name}")
    return raw


_FIXED = re.compile(r"-?(0|[1-9][0-9]*)\.(\d*)")
_SCI = re.compile(r"-?[1-9]\.(\d+)E[+-]\d{3}")


def _number(token, *, part=False):
    if m := _SCI.fullmatch(token):
        valid = len(m[1]) == (17 if part else 16)
    elif m := _FIXED.fullmatch(token):
        digits = len(m[2]) + (len(m[1]) if m[1] != "0" or not m[2].strip("0") else 0)
        valid = digits == 17
    else:
        raise ValueError("invalid plot number")
    x = float(token)
    if not valid or not math.isfinite(x) or ("E" in token) != (0 < abs(x) < 0.1 or abs(x) >= 1e17):
        raise ValueError("invalid plot precision or magnitude")
    return x


def _row(lines, schema):
    """R is a real column, C a complex pair and I a signed connection index."""
    text = next(lines, None)
    widths = {"R": 26, "C": 54, "I": 12}
    if text is None or len(text) != sum(widths[k] for k in schema):
        raise ValueError("missing plot row or unexpected width")
    start = 0
    fields = []
    for kind in schema:
        stop = start + widths[kind]
        field = text[start:stop]
        start = stop
        token = field.strip(" ")
        if kind == "R":
            if len(field) - len(field.rstrip(" ")) != (0 if "E" in token else 5):
                raise ValueError("misaligned plot number")
            fields.append(_number(token))
        elif kind == "C":
            if not re.fullmatch(r" +\([^ ,]+,[^ ,]+\)", field):
                raise ValueError("malformed plot phasor")
            fields.extend(_number(part, part=True) for part in token[1:-1].split(","))
        else:
            if not re.fullmatch(r" +-?(?:0|[1-9][0-9]*)", field):
                raise ValueError("malformed plot index")
            fields.append(int(token))
    return fields


def _contents(data):
    if not isinstance(data, bytes):
        raise ValueError("missing unit-8 data")
    text = data.replace(b"\r\n", b"\n").decode("ascii")
    if text and (not text.endswith("\n") or re.search(r"[^ -~\n]", text)):
        raise ValueError("malformed unit-8 records")
    return iter(text.splitlines())


def _selectors(deck):
    """Read free GE I2 (absent in the listing) and PL selectors by job."""
    jobs, plots = {}, []
    for line in deck.decode("ascii").splitlines():
        code = line[:2].upper()
        if code not in ("GE", "PL"):
            continue
        tokens = line[2:].partition("!")[0].replace(",", " ").split() + ["0"] * 4
        if code == "GE":
            flag = int(tokens[1].removesuffix("."))
            if flag not in (0, 1, 2):
                raise ValueError("unsupported geometry plot request")
            jobs[len(jobs) + 1] = flag
        else:
            plots.append((len(jobs), tuple(int(t.removesuffix(".")) for t in tokens[:4])))
    return jobs, plots


def _sections(report, name, deck):
    ge = {}
    if deck is not None:
        ge, plots = _selectors(deck)
        if plots != [(job, ints) for job, _, code, ints, _ in report.controls if code == "PL"]:
            raise ValueError("plot requests differ from input")
    if deck is None and name == "fort.8":
        if report.controls[-1][0] != 1:
            raise ValueError("multi-job GE check requires input bytes")
        ge = {1: 1}
    active = {}
    current = "fort.8"
    job = 0
    flags = (0, 0, 0, 0)
    for j, serial, code, ints, reals in report.controls:
        if j != job:
            if current == name and (ge.get(j) or flags[0] == 1):
                active[j, 0] = (0, 0, 0, 0)
            flags = (0, 0, 0, 0)
            job = j
        if code == "PL":
            mode, rep, comp, index = ints
            valid = (
                (mode in (0, 4, 5) and not any(ints[1:]))
                or (mode == 1 and rep in range(3) and comp in range(5) and not index)
                or (mode == 2 and rep in (1, 2) and comp in range(1, 6) and index in range(4))
                or (mode == 3 and rep in (1, 2, 3) and comp in range(4) and index in range(5))
            )
            if not valid or any(reals):
                raise ValueError("unsupported plot selectors")
            current = "PLTDAT.NEC"
            flags = ints
        if current == name and flags[0]:
            active[j, serial] = flags
    if name == "PLTDAT.NEC" and current != name:
        raise ValueError("plot file without a PL request")
    if deck is not None and job != len(ge):
        raise ValueError("missing GE flags in input deck")
    selected = []
    for t in report.tables:
        flags = active.get((t.job, t.card_number))
        if flags is None:
            continue
        mode, i, j, k = flags
        include = (
            (mode == 0 and t.kind == "segment")
            or (mode == 1 and t.kind == "current" and i in (1, 2))
            or (mode == 1 and t.kind == "patch_current" and 1 <= j <= 4)
            or (mode == 2 and t.kind in ("NE", "NH") and i in (1, 2) and 1 <= j <= 4)
            or (mode == 3 and t.kind == "RP" and i in (1, 2) and (j in (1, 2) or 1 <= k <= 3))
        )
        if include and t.rows:
            selected.append((t, flags))
    if name == "fort.8" and not selected:
        raise ValueError("geometry file without geometry rows")
    return selected


def _printed(actual, listed, digits, *, scientific=False):
    """The unrounded file value must lie in the printed cell's roundoff interval."""
    increment = 10.0**-digits
    if scientific:
        exponent = np.floor(np.log10(np.maximum(np.abs(actual), 1e-300)))
        increment = np.where(actual == 0, 0, 10.0 ** (exponent - digits))
    if not np.all(np.abs(actual - listed) <= 0.500001 * increment):
        raise ValueError("plot data inconsistent with listing")


def _phasors(pairs, listed, *, cartesian, digits, phase_digits=2):
    """Check printed components before comparing phasors across files."""
    x, y = pairs
    if cartesian:
        z = x + 1j * y
        if phase_digits is None:
            _printed(x, listed[0], digits, scientific=True)
            _printed(y, listed[1], digits, scientific=True)
            return z
        x = np.abs(z)
        y = np.where(z == 0, 0, np.arctan2(y, pairs[0]) * 57.29577951)
    else:
        if np.any(x < 0):
            raise ValueError("negative plot magnitude")
        z = x * np.exp(1j * np.deg2rad(y))
    _printed(x, listed[0], digits, scientific=True)
    _printed(y, listed[1], phase_digits)
    return z


def _columns(lines, table, flags):
    """Return coordinates, complex samples and gains for one printed table."""
    _, i, j, k = flags
    t = np.asarray(table.rows).T
    n = len(table.rows)

    def read(schema):
        return np.array([_row(lines, schema) for _ in range(n)]).T

    if table.kind == "segment":
        raw = read("R" * 7 + "I" * 3)
        _printed(raw[:7], t[1:8], 5)
        if not np.array_equal(raw[7:], t[8:11]):
            raise ValueError("wrong geometry plot connectivity")
        return raw, None, None
    if table.kind == "current":
        if i == 1:
            z = _phasors(read("C"), t[6:8], cartesian=True, digits=4, phase_digits=None)
        else:
            z = _phasors(read("RR"), t[8:10], cartesian=False, digits=4, phase_digits=3)
        return None, z, None
    if table.kind in ("patch_current", "NE", "NH"):
        patch = table.kind == "patch_current"
        cartesian = patch or i == 1
        components = np.arange(3) if j == 4 else np.array([j - 1])
        schema = ("C" if cartesian else "RR") * len(components)
        raw = read(schema if patch else "R" + schema)
        point = None
        if not patch:
            point, raw = raw[0], raw[1:]
            _printed(point, t[(k or 1) - 1], 4)
        indexes = (8 if patch else 3) + 2 * components
        z = _phasors(
            (raw[::2], raw[1::2]),
            (t[indexes], t[indexes + 1]),
            cartesian=cartesian,
            digits=2 if patch else 4,
            phase_digits=None if patch else 2,
        )
        return point, z, None
    field, gain = j in (1, 2), 1 <= k <= 3
    # RDPAT writes separate, possibly interleaved field and gain records.
    raw = np.array(
        [
            (_row(lines, "RRR") if field else []) + (_row(lines, "RR") if gain else [])
            for _ in range(n)
        ]
    ).T
    point = raw[0]
    _printed(point, t[i - 1], 2)
    z = power = None
    if field:
        offset = 6 + 2 * j
        z = _phasors(raw[1:3], t[offset : offset + 2], cartesian=False, digits=5)
    if gain:
        if not np.array_equal(point, raw[-2]):
            raise ValueError("plot field and gain have different angles")
        power = raw[-1]
        if np.any((power < -200) & (power != -999.99)):
            raise ValueError("invalid plot gain floor")
        _printed(power, t[k + 1], 2)
    return point, z, power


def _check_values(table, flags, ref, got):
    point, values, gains = ref
    other_point, other_values, other_gains = got
    if point is not None and not np.allclose(point, other_point, rtol=1e-10, atol=1e-12):
        raise ValueError("unit-8 sample coordinates or order differ")
    if values is not None:
        rate = 1e-5 if table.kind in ("current", "patch_current") else 1e-4
        floor = 1e-15 if table.kind == "NH" else 1e-12
        floor = max(floor, 1e-6 * np.max(abs(values)))
        if not np.all(abs(values - other_values) <= np.maximum(floor, rate * abs(values))):
            raise ValueError("unit-8 complex values differ")
    if gains is not None:
        peak = max(gains) if flags[3] == 3 else max(row[4] for row in table.rows)
        high = np.maximum(gains, other_gains)
        resolved = (high >= peak - 60) & (high > -999.99)
        if np.any(abs(gains[resolved] - other_gains[resolved]) > 0.01):
            raise ValueError("unit-8 resolved gains differ")


def _compare(name, reference, candidate, reference_text, candidate_text, deck):
    ref, got = read_report(reference_text), read_report(candidate_text)
    if ref.controls != got.controls:
        raise ValueError("plot controls differ")
    left, right = _contents(reference), _contents(candidate)
    sources = _sections(ref, name, deck)
    targets = _sections(got, name, deck)
    for (table, flags), (other, selectors) in zip(sources, targets, strict=True):
        if (
            table.identity != other.identity
            or len(table.rows) != len(other.rows)
            or flags != selectors
        ):
            raise ValueError("plot table identity, length or selection differs")
        try:
            a = _columns(left, table, flags)
            b = _columns(right, other, selectors)
            _check_values(table, flags, a, b)
        except ValueError as exc:
            raise ValueError(f"{name} {table.identity}: {exc}") from exc
    if next(left, None) is not None or next(right, None) is not None:
        raise ValueError(f"unexpected rows after {name} data")


def compare(
    reference: bytes,
    candidate: bytes,
    *,
    reference_text: str,
    candidate_text: str,
    deck: bytes | None = None,
) -> None:
    """Check PLTDAT.NEC. Pass input bytes when the stream uses GE I2."""
    _compare("PLTDAT.NEC", reference, candidate, reference_text, candidate_text, deck)


def compare_geometry(
    reference: bytes,
    candidate: bytes,
    *,
    reference_text: str,
    candidate_text: str,
    deck: bytes | None = None,
) -> None:
    """Check fort.8. Pass input bytes to identify the requested jobs in a stream."""
    _compare("fort.8", reference, candidate, reference_text, candidate_text, deck)
