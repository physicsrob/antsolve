"""Bounded binary reader and writer for the two hosted NEC-2 NGF formats."""

import math
import struct
from dataclasses import InitVar, astuple, dataclass, field, replace
from typing import ClassVar

import numpy as np

from ..geometry import endpoints
from ..kernels import NEC2, Geometry, Plan
from ..kernels.extension import Dense
from ..kernels.somnec import GroundTable, generate, matches, read_grid
from ..kernels.somnec.table import DR, DT, NR, NT, R0, T0
from ..model import Model, RadialScreen, Wire
from . import factors
from .geometry import joined, patch_records, read_patches, read_wires, wire_records


@dataclass(frozen=True)
class _Format:
    name: str
    integer: str
    words: int
    width: int

    @property
    def header(self):
        i = self.integer
        return struct.Struct(f"<4{i}2d4{i}4d2{i}")

    @property
    def integers(self):
        return np.dtype("<" + self.integer)


_FORMATS = {
    "fixed-bz": _Format("fort.20", "q", 13, 6),
    "free": _Format("NGF2D.NEC", "i", 19, 4),
}


def _format(dialect):
    if dialect not in _FORMATS:
        raise ValueError("unknown NGF dialect")
    return _FORMATS[dialect]


def filename(dialect):
    """Native numerical Green's function file name for this input profile."""
    return _format(dialect).name


def _frame(data):
    marker = struct.pack("<i", len(data))
    return marker + data + marker


class _Reader:
    def __init__(self, data):
        self.data = memoryview(data)
        self.offset = 0

    def record(self, size):
        first = self.offset
        end = first + size + 8
        marker = struct.pack("<i", size)
        if (
            end > len(self.data)
            or self.data[first : first + 4] != marker
            or self.data[end - 4 : end] != marker
        ):
            raise ValueError(f"invalid NGF record size or framing at byte {first}")
        self.offset = end
        return self.data[first + 4 : end - 4]

    def array(self, dtype, shape):
        data = self.record(np.dtype(dtype).itemsize * math.prod(shape))
        return np.frombuffer(data, dtype=dtype).reshape(shape)


def _encode_comments(comments, fmt):
    lines = tuple(comments) or ("",)
    if len(lines) > 5:
        lines = (*lines[:4], lines[-1])
    buf = bytearray()
    for line in lines:
        raw = line[: fmt.words * fmt.width].encode("ascii")
        for j in range(fmt.words):
            buf.extend(raw[j * fmt.width : (j + 1) * fmt.width].ljust(8))
    return len(lines), bytes(buf).ljust(fmt.words * 8 * 5, b"\0")


def _comments(record, fmt, count):
    # The host uses double-precision slots even for 13A6 and 19A4.
    text = np.frombuffer(record, dtype="u1").reshape(5, fmt.words, 8)
    return tuple(row[:, : fmt.width].tobytes().decode("ascii").rstrip(" ") for row in text[:count])


def _grid(table, fmt):
    packed = b"".join(
        region.detach()
        .cpu()
        .permute(2, 1, 0)
        .resolve_conj()
        .numpy()
        .astype("<c16", copy=False)
        .tobytes()
        for region in table.regions
    )
    tail = struct.pack(
        "<14d6" + fmt.integer,
        table.epsc.real,
        table.epsc.imag,
        *DR,
        *DT,
        *R0,
        *T0,
        *NR,
        *NT,
    )
    return packed + tail


def _sizes(n, cell_n, m, cell_m, dialect):
    total, cell = n + 2 * m, cell_n + 2 * cell_m
    if (
        min(n, cell_n, m, cell_m) < 0
        or not 0 < cell <= total <= 4096
        or (dialect == "fixed-bz" and n + m > 300)
        or total % cell
        or total // cell > 16
        or cell_n * (total // cell) != n
        or cell_m * (total // cell) != m
    ):
        raise ValueError("invalid or unsupported NGF dimensions")
    return total, cell, total // cell


@dataclass(frozen=True, eq=False)
class SavedGreen:
    """A parsed native factor file for a single frequency.

    The model contains one Wire per segment. Its coordinates are in metres
    with joined endpoints reconciled by ICON. Segments retain the raw GF 1
    endpoints. Geometry holds the original normalized values. Loading is
    the optional ZARRAY in ohms per normalized segment length. The file
    retains no original LD cards, EK switch, KH value or feed definition.
    Obtain this record from read_green or WG. Changing the structure
    requires a new calculation with its own factors.
    """

    # Non-native factors may supply the same geometry to the parser, but
    # they must never enter the NEC-2 equation solver.
    native: ClassVar[bool] = True
    dialect: str
    model: Model
    comments: tuple[str, ...]
    geometry: Geometry
    segments: tuple[Wire, ...]
    loading: tuple[complex, ...]
    case: int
    storage: int
    sections: int
    _data: bytes = field(repr=False)
    _grid_data: bytes | None = field(repr=False)
    decoded_factors: InitVar[factors.Factors | Dense]
    _factors: factors.Factors | Dense = field(init=False, repr=False)

    def __post_init__(self, decoded_factors):
        # A file and its operator are inseparable. Require the decoder to
        # supply factors explicitly so dataclasses.replace cannot silently
        # carry an existing LU over to a different model or method.
        object.__setattr__(self, "_factors", decoded_factors)

    @property
    def ground_table(self) -> GroundTable | None:
        """Return a fresh, caller-owned copy of the embedded Sommerfeld table."""
        return read_grid(self._grid_data) if self._grid_data is not None else None

    def to_bytes(self) -> bytes:
        return self._data

    def _matches(self, event, solver: str, subdivisions: int | tuple[int, ...]) -> bool:
        """Native files store individual wire segments and omit the original load cards."""
        model = event.model
        return (
            solver == "nec2"
            and (subdivisions == 1 or subdivisions == (1,) * self.model.n)
            and model.n == self.model.n
            and model.f == self.model.f
            and len(model.patches) == len(self.model.patches)
        )

    def __reduce__(self):
        # The native bytes contain the geometry and factors in either profile.
        return read_green, (self._data,)

    def solve(self, rhs):
        """Solve A x = rhs in physical wire/patch order, including multiple columns."""
        return self._factors.solve(rhs)

    def matrix(self):
        """Reconstruct a private complex128 operator in observation/source order."""
        return self._factors.matrix()


def read_green(data: bytes, *, dialect=None) -> SavedGreen:
    """Decode one GNU little-endian native NGF file, optionally enforcing a dialect."""
    if not isinstance(data, bytes):
        raise TypeError("NGF input must be bytes")
    reader = _Reader(data)
    if dialect is None:
        dialect = next(
            (d for d, f in _FORMATS.items() if data[:4] == struct.pack("<i", f.header.size)), None
        )
    fmt = _format(dialect)
    header = fmt.header.unpack(reader.record(fmt.header.size))
    (
        n,
        cell_n,
        m,
        cell_m,
        wave,
        mhz,
        symmetry,
        ksymp,
        iperf,
        radials,
        eps,
        sigma,
        screen_length,
        screen_radius,
        loads,
        count,
    ) = header
    total, cell, sections = _sizes(n, cell_n, m, cell_m, dialect)
    if (
        not 1 <= count <= 5
        or not 0 <= loads <= (30 if dialect == "fixed-bz" else 300)
        or (loads and not n)
        or ksymp not in (1, 2)
        or iperf not in (0, 1, 2)
        or (ksymp == 1 and iperf != 0)
        or radials < 0
        or mhz <= 0
        or not all(map(math.isfinite, (mhz, wave, eps, sigma)))
        or not math.isclose(wave, NEC2.wavelength(mhz), rel_tol=1e-12)
    ):
        raise ValueError("invalid or unsupported NGF header")
    if (sections == 1) != (symmetry == 0):
        raise ValueError("inconsistent NGF symmetry header")
    ground = -1 if ksymp == 1 else iperf
    if ground in (0, 2) and (eps <= 0 or sigma < 0):
        raise ValueError("invalid NGF ground")
    screen = None
    if radials:
        if ground != 0 or not (0 < screen_length < math.inf and 0 < screen_radius < math.inf):
            raise ValueError("invalid NGF radial screen")
        screen = RadialScreen(radials, screen_length, screen_radius)
    geometry, segments, links = read_wires(reader, n, wave, fmt.integers)
    loading = tuple(reader.array("<c16", (n,)).tolist()) if loads else ()
    if not np.isfinite(loading).all():
        raise ValueError("nonfinite NGF load")
    patches = read_patches(reader, m, wave)
    wires, contacts = joined(segments, links, patches)
    # GFIL retains connections but does not save the GE selector. A
    # positive self link is the image continuation of a grounded end.
    grounded = any(i == x for row in links for i, x in enumerate(row, 1))
    model = Model(
        wires,
        (),
        mhz,
        ground,
        soil=(eps, sigma),
        patches=patches,
        patch_connections=contacts,
        symmetry=symmetry,
        cell_segments=cell_n,
        cell_patches=cell_m,
        ge=int(grounded),
        screen=screen,
    )
    restored, _ = endpoints(model)
    for side, row in zip((-1, 1), links, strict=True):
        if any(restored[i, side] != x for i, x in enumerate(row)):
            raise ValueError("inconsistent NGF wire topology")
    storage = factors.Storage(*reader.array(fmt.integers, (8,)).tolist())
    storage.validate(total, cell, dialect)
    grid = None
    if ground == 2:
        grid = _frame(reader.record(17200 + 6 * fmt.integers.itemsize).tobytes())
        if not matches(read_grid(grid).epsc, complex(eps, -sigma * wave * NEC2.soil_loss)):
            raise ValueError("NGF permittivity differs from SOMNEC grid")
    table = factors.modes(sections, symmetry)
    if sections > 1:
        native = reader.array("<c16", (sections, sections)).T
        if not np.allclose(native[1:, 1:], table[1:, 1:], rtol=1e-12, atol=1e-13):
            raise ValueError("invalid NGF symmetry coefficients")
        table = native
    size = total * fmt.integers.itemsize
    last = reader.record(size + 5 * fmt.words * 8)
    indices = np.frombuffer(last[:size], dtype=fmt.integers).reshape(sections, cell)
    comments = _comments(last[size:], fmt, count)
    if any(any(not 32 <= ord(ch) <= 126 for ch in row) for row in comments):
        raise ValueError("invalid NGF comment")
    # Check the combined record length before an allocation based on the header.
    if storage.case < 3:
        expected = 8 + 16 * total * cell
    elif storage.case == 4:
        expected = sections * (8 + 16 * cell**2)
    else:
        expected = 2 * sections * storage.mode_blocks * (8 + 16 * storage.size)
    if len(data) - reader.offset != expected:
        raise ValueError("invalid NGF factor payload length")
    modes = factors.Factors.read(reader, n, m, storage, table, indices, dialect)
    if reader.offset != len(data):
        raise ValueError("trailing NGF data")
    return SavedGreen(
        dialect,
        model,
        comments,
        geometry,
        segments,
        loading,
        storage.case,
        storage.size,
        sections,
        data,
        grid,
        modes,
    )


def save_green(
    model: Model, matrix, *, dialect, comments=(), ground_table=None, kh=1.0, reserve=True
) -> SavedGreen:
    """Store an assembled system in the legacy dialect's numerical Green file.

    Pass all rows and columns in backend observation/source order. When
    WG follows a previously filled structure, use reserve=False.
    """
    fmt = _format(dialect)
    n, m = model.n, len(model.patches)
    cell_n, cell_m = model.cell_n, model.cell_patches if model.symmetry else m
    total, cell, sections = _sizes(n, cell_n, m, cell_m, dialect)
    if not (math.isfinite(model.f) and model.f > 0):
        raise ValueError("invalid NGF frequency")
    if model.ground not in (-1, 0, 1, 2):
        raise ValueError("invalid NGF ground")
    wave = NEC2.wavelength(model.f)
    scale = model.f / NEC2.speed_mhz
    eps, sigma = model.soil if model.ground in (0, 2) else (0.0, 0.0)
    if sigma < 0:
        sigma = -sigma / (NEC2.soil_loss * wave)
    if model.ground == 2 and ground_table is None:
        ground_table = generate(eps, sigma, model.f)
    if model.ground != 2 and ground_table is not None:
        raise ValueError("NGF ground table requires GN 2")
    screen = model.screen
    if screen is not None and (model.ground != 0 or screen.count <= 0):
        raise ValueError("NGF radial screen requires GN 0 and a positive count")
    count, labels = _encode_comments(comments, fmt)
    header = fmt.header.pack(
        n,
        cell_n,
        m,
        cell_m,
        wave,
        model.f,
        model.symmetry,
        1 if model.ground == -1 else 2,
        max(0, model.ground),
        screen.count if screen else 0,
        eps,
        sigma,
        screen.length if screen else 0.0,
        screen.radius if screen else 0.0,
        len(model.loads),
        count,
    )
    records = [header]
    if n:
        records.extend(wire_records(model, scale, fmt.integers))
        if model.loads:
            plan = Plan(replace(model, patches=(), sources=()), kh=kh, ground_table=ground_table)
            normalized = plan.geometry()
            loading = plan.model_loads(normalized) / normalized.length
            first = loading[:cell_n].detach().cpu().numpy().astype("<c16", copy=False)
            records.append(first.tobytes() * sections)
    if m:
        records.extend(patch_records(model.patches, scale))
    storage = factors.Storage.for_job(total, cell, dialect, reserve=reserve)
    records.append(np.asarray(astuple(storage), dtype=fmt.integers).tobytes())
    if ground_table is not None:
        records.append(_grid(ground_table, fmt))
    table = factors.modes(sections, model.symmetry)
    if sections > 1:
        records.append(table.T.tobytes())
    indices, blocks = factors.pack(matrix, n, m, table, storage, dialect)
    records.append(indices.astype(fmt.integers).tobytes() + labels)
    records.extend(blocks)
    return read_green(b"".join(map(_frame, records)), dialect=dialect)
