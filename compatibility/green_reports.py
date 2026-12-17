"""Check GNU numerical Green files independently of the simulation backend.

The WG records contain modal LU factors. Recover each mode with NumPy,
including the native row permutations, before applying the operator limit.
"""

from dataclasses import dataclass
from pathlib import Path
import re
import struct

import numpy as np

from .fortran.build import sha
from .fortran.pilot import listing_hash
from .printed.replay import records
from .surface_reports import read_report

_PUBLIC = {
    "fixed": (
        "printed-guide/runs/nec/guide10",
        "fort.20",
        "9bf1118032f22c9ec3a3c4d05d564a625db67a31f0c7a0e3c3b83ce5a0a1b3c6",
    ),
    "free": (
        "models/dx/guide10",
        "NGF2D.NEC",
        "b004c71e0203fef7ae7179c4f74e61c2730910ca29e3b49a31802d55fc7264e7",
    ),
}


def load_public(study: Path, name: str, profile: str) -> dict[str, bytes]:
    """Bind archived guide 10 outputs to the authenticated inventory jobs."""
    if name not in ("guide10", "public/guide10") or profile not in _PUBLIC:
        return {}
    from .acceptance.inventory import fixtures

    (case,) = fixtures("public", profile, ("guide10",))
    deck, text = case.load(study)
    folder, filename, expected = _PUBLIC[profile]
    run = study / folder
    data = (run / filename).read_bytes()
    if sha(data) != expected:
        raise ValueError("unverified public WG file")
    # The free-profile captures copied only the deck and report into
    # public/. Check them against the directory containing the binary.
    if profile == "free" and (
        (run / "case.nec").read_bytes() != deck
        or listing_hash((run / "case.out").read_text("ascii")) != listing_hash(text)
        or (run / "nec2dx.status").read_text().strip() != "0"
        or (run / "nec2dx.stderr").read_bytes()
    ):
        raise ValueError("unverified source of the NEC2DX WG file")
    return {filename: data}


class _Tape:
    def __init__(self, data):
        if not isinstance(data, bytes):
            raise ValueError("expected WG file bytes")
        self.records = records(memoryview(data))
        header = next(self.records, b"")
        if len(header) not in (88, 128):
            raise ValueError("unknown WG integer width or header length")
        self.fixed = len(header) == 128
        self.integer = np.dtype("<i8" if self.fixed else "<i4")
        schema = "<4q2d4q4d2q" if self.fixed else "<4i2d4i4d2i"
        self.header = struct.unpack(schema, header)

    def take(self, size):
        raw = next(self.records, None)
        if raw is None or len(raw) != size:
            raise ValueError(f"missing or malformed WG record of {size} bytes")
        return raw

    def array(self, shape, dtype="<f8"):
        dtype = np.dtype(dtype)
        data = self.take(int(np.prod(shape)) * dtype.itemsize)
        values = np.frombuffer(data, dtype).reshape(shape)
        if not np.isfinite(values).all():
            raise ValueError("nonfinite WG record")
        return values


def _operator(raw, indices, *, disk, fixed):
    """Recover A by assigning multipliers directly to their physical rows."""
    n = len(indices)
    if not disk and not fixed:
        # The later FACTR writes its triangular data in Fortran order.
        raw = raw.T
    if np.any(np.diag(raw) == 0):
        raise ValueError("zero WG diagonal")
    labels = np.arange(1, n + 1)
    if disk:
        if not np.array_equal(np.sort(indices), labels):
            raise ValueError("invalid WG disk permutation")
        # LUNSCR applies all swaps to L. Disk factors represent A.T.
        lower = np.eye(n) + np.tril(raw, -1)
        a = (lower[np.argsort(indices)] @ np.triu(raw)).T
    else:
        lower = np.zeros_like(raw)
        for k, p in enumerate(indices):
            if not k < p <= n:
                raise ValueError("invalid WG pivot")
            labels[k], labels[p - 1] = labels[p - 1], labels[k]
            # At step k FACTR swaps the trailing matrix. Earlier columns
            # of multipliers still refer to their earlier row permutations.
            lower[labels[k] - 1, k] = 1
            lower[labels[k + 1 :] - 1, k] = raw[k + 1 :, k]
        a = lower @ np.triu(raw)
    if not np.isfinite(a).all():
        raise ValueError("nonfinite reconstructed WG operator")
    return a


def _matrices(tape, pivots, storage):
    sections, size = pivots.shape
    case, _, _, _, blocks, width, last, words = storage
    if case < 3:
        raw = tape.array((size, sections, size), "<c16")
    for section, indices in enumerate(pivots):
        if case < 3:
            lu = raw[:, section, :]
        elif case == 4:
            lu = tape.array((size, size), "<c16")
        else:
            # The short last block can contain stale COMMON data in unused
            # columns. Check both forward and reverse streams on active rows.
            lu = np.empty((size, size), dtype=complex)
            for index in range(2 * blocks):
                block = min(index, 2 * blocks - index - 1)
                length = last if block == blocks - 1 else width
                start = block * width
                data = np.frombuffer(tape.take(16 * words), "<c16", count=size * length)
                values = data.reshape(length, size).T
                target = lu[:, start : start + length]
                if not np.isfinite(values).all():
                    raise ValueError("nonfinite disk WG block")
                if index < blocks:
                    target[:] = values
                elif not np.array_equal(target, values):
                    raise ValueError("inconsistent forward and reverse WG blocks")
        yield _operator(lu, indices, disk=case in (3, 5), fixed=tape.fixed)


def _partition(tape, size, sections):
    part = tuple(map(int, tape.array((8,), tape.integer)))
    case, *dims, words = part
    if case not in ((1, 3) if sections == 1 else (2, 4, 5)):
        raise ValueError("invalid WG storage case")
    if case < 3:
        # Only the first partition is meaningful for an in-core file.
        if dims[:3] != [1, size, size] or words != size * size * sections:
            raise ValueError("invalid WG in-core storage dimensions")
        return (case, *dims[:3], 0, 0, 0, words)
    for blocks, width, last in (dims[:3], dims[3:]):
        if not (blocks > 0 and 1 <= last <= width <= size and (blocks - 1) * width + last == size):
            raise ValueError("invalid WG block partition")
    if (
        words != size * dims[4]
        or (case == 4 and dims[3] != 1)
        or (case == 3 and dims[:3] != dims[3:])
    ):
        raise ValueError("inconsistent WG matrix storage")
    return part


def _labels(tape, size, sections, count):
    words, width = (13, 6) if tape.fixed else (19, 4)
    n = sections * size
    offset = n * tape.integer.itemsize
    raw = tape.take(offset + 5 * 8 * words)
    ip = np.frombuffer(raw, tape.integer, count=n).reshape(sections, size)
    lines = np.frombuffer(raw, "u1", offset=offset).reshape(5, words, 8)
    names = tuple(row[:, :width].tobytes().decode("ascii").rstrip(" ") for row in lines[:count])
    if not all(line.isprintable() for line in names):
        raise ValueError("invalid WG comment")
    return ip, names


def _grid(tape):
    # AR1, AR2 and AR3 precede EPSCF and the 12 region parameters.
    raw = tape.take(17200 + 6 * tape.integer.itemsize)
    grid = np.frombuffer(raw, "<c16", count=1069)
    steps = np.frombuffer(raw, "<f8", count=12, offset=1069 * 16)
    dimensions = np.frombuffer(raw, tape.integer, offset=17200)
    if not (
        np.isfinite(grid).all()
        and tuple(dimensions) == (11, 17, 9, 10, 5, 8)
        and tuple(steps)
        == (
            0.02,
            0.05,
            0.1,
            0.1745329252,
            0.0872664626,
            0.1745329252,
            0,
            0.2,
            0.2,
            0,
            0,
            0.3490658504,
        )
    ):
        raise ValueError("invalid embedded SOMNEC grid")
    return grid[:-1], grid[-1]


@dataclass(frozen=True)
class _Snapshot:
    fixed: bool
    identity: tuple
    frequency: tuple
    material: tuple
    wires: np.ndarray
    topology: np.ndarray
    patches: np.ndarray
    loads: np.ndarray
    storage: tuple
    grid: np.ndarray
    transform: np.ndarray
    comments: tuple
    matrices: tuple


def _decode(data):
    tape = _Tape(data)
    (
        n,
        nw,
        m,
        mp,
        wave,
        freq,
        symmetry,
        plane,
        ground,
        radials,
        eps,
        sigma,
        length,
        radius,
        loads,
        count,
    ) = tape.header
    total, size = n + 2 * m, nw + 2 * mp
    if (
        min(n, nw, m, mp) < 0
        or not 0 < size <= total <= 5000
        or (tape.fixed and n + m > 300)
        or total % size
        or total // size > 16
        or (nw * (total // size), mp * (total // size)) != (n, m)
        or (size == total) != (symmetry == 0)
        or (symmetry > 0 and total // size not in (2, 4, 8))
        or not 1 <= count <= 5
        or not 0 <= loads <= (30 if tape.fixed else 300)
        or (loads and not n)
        or plane not in (1, 2)
        or ground not in (0, 1, 2)
        or (plane == 1 and ground)
        or radials < 0
        or (radials and (plane != 2 or ground != 0))
        or min(wave, freq) <= 0
        or not np.isclose(wave * freq, 299.8, rtol=1e-10, atol=1e-12)
    ):
        raise ValueError("invalid WG header")
    sections = total // size
    identity = (n, nw, m, mp, symmetry, plane, ground, radials, loads)
    material = ()
    if plane == 2 and ground != 1:
        material = (eps, sigma)
        if eps <= 0 or sigma < 0:
            raise ValueError("invalid WG ground")
    if radials:
        material += (length, radius)
        if min(length, radius) <= 0:
            raise ValueError("invalid WG radial screen")
    if not np.isfinite(material).all():
        raise ValueError("nonfinite WG material")
    wires = np.empty((0, 8))
    topology = np.empty((0, 3), int)
    if n:
        wires = np.vstack([tape.array((rows, n)) for rows in (3, 3, 2)]).T
        topology = np.vstack([tape.array((rows, n), tape.integer) for rows in (2, 1)]).T
        links = topology[:, :2]
        if np.any((links < -n) | ((links > n) & ((links <= 10000) | (links > 10000 + m - 3)))):
            raise ValueError("invalid WG connection index")
        if np.any(wires[:, 3:5] <= 0) or not np.allclose(
            np.linalg.norm(wires[:, 5:], axis=1), 1, rtol=1e-8, atol=0
        ):
            raise ValueError("invalid WG wire dimensions")
    loading = tape.array((n,), "<c16") if loads else np.empty(0)
    patches = np.empty((0, 11))
    if m:
        # Slots descend from LD and store the second tangent in overlaid
        # real-valued fields even when the 1981 WRITE names integer arrays.
        patches = np.vstack([tape.array((rows, m)) for rows in (3, 3, 2, 2, 1)]).T[::-1]
        if np.any(patches[:, 4] <= 0) or np.any(abs(patches[:, 7]) != 1):
            raise ValueError("invalid WG patch dimensions")
    storage = _partition(tape, size, sections)
    grid = np.empty(0)
    if ground == 2:
        grid, epsc = _grid(tape)
        material += (epsc,)
        medium = complex(eps, -sigma * wave * 59.96)
        if not abs((epsc - medium) / medium) < 0.001:
            raise ValueError("inconsistent embedded SOMNEC dielectric")
    transform = np.empty((0, 0))
    if sections > 1:
        raw = tape.take(16 * sections**2)
        matrix = np.frombuffer(raw, "<c16").reshape(sections, sections).T
        # FBLOCK leaves the first row and column untouched on GR. SOLVES
        # and CMSET supply these coefficients implicitly.
        transform = matrix[1:, 1:] if symmetry < 0 else matrix
        if not np.isfinite(transform).all():
            raise ValueError("invalid WG symmetry transform")
    pivots, comments = _labels(tape, size, sections, count)
    matrices = tuple(_matrices(tape, pivots, storage))
    if next(tape.records, None) is not None:
        raise ValueError("trailing WG data")
    return _Snapshot(
        tape.fixed,
        identity,
        (freq, wave),
        material,
        wires,
        topology,
        patches,
        loading,
        storage,
        grid,
        transform,
        comments,
        matrices,
    )


def _check_geometry(snapshot, tables):
    n, _, m, *_ = snapshot.identity
    wave = snapshot.frequency[1]
    if len(tables.get("segment", ())) != n or len(tables.get("patch", ())) != m:
        raise ValueError("WG and listing geometry counts differ")
    if n:
        seg = np.asarray(tables["segment"])
        numbers = np.arange(1, n + 1)
        if not (
            np.array_equal(seg[:, 0], numbers)
            and np.array_equal(seg[:, 9], numbers)
            and np.array_equal(seg[:, [8, 10, 11]], snapshot.topology)
        ):
            raise ValueError("WG and listing connections differ")
        wire = snapshot.wires
        if not np.allclose(seg[:, [1, 2, 3, 4, 7]], wire[:, :5] * wave, rtol=0, atol=1.00001e-5):
            raise ValueError("WG and listing wire dimensions differ")
        x, y, z = wire[:, 5:].T
        azimuth = np.where((x != 0) | (y != 0), np.degrees(np.arctan2(y, x)), 0)
        elevation = np.degrees(np.arcsin(np.clip(z, -1, 1)))
        if np.any(abs(elevation - seg[:, 5]) > 1.00001e-5) or np.any(
            abs((azimuth - seg[:, 6] + 180) % 360 - 180) > 1.00001e-5
        ):
            raise ValueError("WG and listing wire directions differ")
    if m:
        rows = np.asarray(tables["patch"])
        p = snapshot.patches
        t1, t2 = p[:, [3, 5, 6]], p[:, 8:]
        normal = np.cross(t1, t2) * p[:, 7:8]
        if not (
            np.array_equal(rows[:, 0], np.arange(1, m + 1))
            and np.allclose(rows[:, 1:4], p[:, :3] * wave, rtol=0, atol=1.00001e-5)
            and np.allclose(rows[:, 7], p[:, 4] * wave**2, rtol=0, atol=1.00001e-5)
            and np.allclose(
                rows[:, [4, 5, 6, 8, 9, 10, 11, 12, 13]],
                np.column_stack((normal, t1, t2)),
                rtol=0,
                atol=1.00001e-4,
            )
        ):
            raise ValueError("WG and listing patch geometry differ")


def _title(names):
    # MAIN overwrites the fifth slot on every further CM or CE record.
    return tuple(names if len(names) <= 5 else names[:4] + names[-1:])


def _listing_title(layout, job, width):
    for i, row in enumerate(layout):
        if row == " " * 37 + "- - - - COMMENTS - - - -":
            job -= 1
            if job == 0:
                names = []
                for line in layout[i + 1 :]:
                    if not line:
                        continue
                    if (
                        not isinstance(line, str)
                        or len(line) != 25 + width
                        or not line.startswith(" " * 25)
                    ):
                        break
                    names.append(line[25:].rstrip(" "))
                return _title(names)
    raise ValueError("missing WG title")


def _check_deck(snapshot, deck, jobs):
    job = 1
    names = []
    requested = []
    labels = ()
    width = 78 if snapshot.fixed else 76
    for line in deck.decode("ascii").splitlines():
        code = line[:2].upper()
        if code == "NX":
            job += 1
            names = []
        elif code in ("CM", "CE"):
            names.append(line[2 : 2 + width].rstrip(" "))
        elif code == "WG":
            requested.append(job)
            labels = _title(names)
        elif code == "EN":
            break
    if requested != jobs or labels != snapshot.comments:
        raise ValueError("WG request or title differs from deck")


def _bind(snapshot, text, deck):
    report = read_report(text)
    saves = [(j, s) for j, s, c, _, _ in report.controls if c == "WG"]
    if not saves:
        raise ValueError("file without a WG request")
    if deck is not None:
        _check_deck(snapshot, deck, [job for job, _ in saves])
    job, serial = saves[-1]
    if _listing_title(report.layout, job, 78 if snapshot.fixed else 76) != snapshot.comments:
        raise ValueError("WG and listing comments differ")
    tables = {t.kind: t.rows for t in report.tables if t.job == job and t.card_number <= serial}
    _check_geometry(snapshot, tables)
    if "frequency" not in tables or not np.allclose(
        tables["frequency"][-1], snapshot.frequency, rtol=1e-4, atol=0
    ):
        raise ValueError("WG and listing frequency differ")
    if snapshot.material:
        eps, sigma, *_ = snapshot.material
        expected = complex(eps, -sigma * snapshot.frequency[1] * 59.96)
        if "soil" not in tables or not np.isclose(
            complex(*tables["soil"][-1]), expected, rtol=1.1e-5, atol=1e-9
        ):
            raise ValueError("WG and listing dielectric differ")
    storage = re.findall(
        r"^     MATRIX STORAGE - *(\d+) COMPLEX NUMBERS$", text.replace("\r\n", "\n"), re.M
    )
    if len(storage) != len(saves) or int(storage[-1]) != snapshot.storage[-1]:
        raise ValueError("WG and listing storage differ")
    return report.controls


def _block(a, b, label):
    limit = max(1e-12, 1e-8 * np.linalg.norm(a))
    if not np.isfinite(limit) or not np.linalg.norm(a - b) <= limit:
        raise ValueError(f"WG {label} differs")


def compare(
    ref: bytes,
    candidate: bytes,
    *,
    reference_text: str,
    candidate_text: str,
    deck: bytes | None = None,
) -> None:
    """Check the last saved system, bound to the WG job in each listing."""
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        try:
            a, b = _decode(ref), _decode(candidate)
            if (a.fixed, a.identity, a.comments, a.storage) != (
                b.fixed,
                b.identity,
                b.comments,
                b.storage,
            ):
                raise ValueError("WG layout, metadata or comments differ")
            if not np.array_equal(a.topology, b.topology):
                raise ValueError("WG tag or topology differs")
            for field, rtol, atol in (
                ("frequency", 1e-10, 1e-12),
                ("wires", 1e-10, 1e-12),
                ("patches", 1e-10, 1e-12),
                ("loads", 1e-9, 1e-12),
                ("material", 1e-9, 1e-12),
                ("grid", 1e-10, 1e-9),
            ):
                if not np.allclose(getattr(b, field), getattr(a, field), rtol=rtol, atol=atol):
                    raise ValueError(f"WG {field} differ")
            _block(a.transform, b.transform, "symmetry transform")
            for i, (left, right) in enumerate(zip(a.matrices, b.matrices, strict=True), 1):
                _block(left, right, f"operator in mode {i}")
            if _bind(a, reference_text, deck) != _bind(b, candidate_text, deck):
                raise ValueError("WG listing controls differ")
        except (FloatingPointError, OverflowError) as exc:
            raise ValueError("invalid WG numeric range") from exc
