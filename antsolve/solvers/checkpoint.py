"""Method-bound LU checkpoints for the two wire solvers.

Native NGF remains the wire format for NEC-2 on the input cuts. This format
carries the original geometry and load *laws*, even when there are several
internal unknowns per reported segment. No executable object is deserialized.
"""

import json
import math
import struct
from dataclasses import dataclass, fields, replace
from hashlib import sha256
from itertools import pairwise
from typing import Protocol, runtime_checkable

import numpy as np
import torch

from ..kernels import Geometry, Plan
from ..kernels.arrays import snapshot
from ..kernels.extension import Dense
from ..kernels.somnec import read_grid
from ..model import Model, Patch, RadialScreen, Wire
from ..ngf import SavedGreen
from ..ngf import read_green as read_native
from ..ngf.codec import _format, _frame, _grid
from ..topology import vertices
from . import ends
from .problem import checked_subdivisions

_MAGIC = b"ANTSOLVE"
# The project and solver names changed without changing the stored equations.
_LEGACY_MAGIC = b"NECNEOLU"
_HEADER = struct.Struct("<8sIIII")  # magic, version, metadata bytes, grid bytes, LU dimension
_DIGEST = sha256().digest_size
# The binary layout is common. Each method versions the equation behind its LU.
# V4 includes open-end knots and a different current space and wire equation.
_BASE_VERSIONS = {"nec2": 1, "default": 4}


def _version(record):
    """Keep unaffected factors readable across changes to the wire equation."""
    solver = record["solver"]
    # The symmetric radius correction changes the full Sommerfeld wire
    # matrix. Explicit KH retains the historical single-sided test.
    if (
        solver == "default"
        and record["wires"]
        and record["ground"] == 2
        and record["cutoff"] is None
    ):
        return 5
    return _BASE_VERSIONS[solver]


def _dimension(solver, m, parts):
    if solver != "nec2":
        parts = ends.for_model(m, parts).parts
    return sum(parts) + 2 * len(m.patches)


@runtime_checkable
class Savable(Protocol):
    """Optional export alongside the drive and measurement interface."""

    def saved_operator(self, *, native: bool) -> torch.Tensor | Dense:
        """Native NGF requires the operator. The checkpoint format stores pivoted LU."""
        ...


def supports(method: str) -> bool:
    """Only the two current wire formulations share this unknown layout."""
    return method in _BASE_VERSIONS


@dataclass(frozen=True, eq=False)
class Checkpoint(SavedGreen):
    """A single frequency, original mesh, internal cuts and actual pivoted factors."""

    native = False
    solver: str
    parts: tuple[int, ...]
    cutoff: float | None

    def __reduce__(self):
        return read_green, (self.to_bytes(),)

    def _matches(self, event, solver, subdivisions):
        model = event.model
        parts = subdivisions if isinstance(subdivisions, tuple) else (subdivisions,) * model.n
        if solver == "nec2" and model.patches:
            # The v1 subdivision format predates rectangular-cell metadata.
            # NEC-2's point moments use just the centre, frame and area.
            model = replace(model, patches=tuple(replace(p, aspect=None) for p in model.patches))
        return (
            self.solver == solver
            and self.parts == parts
            and self.cutoff == event._wire_cutoff(solver)
            and self.model == model
        )

    def controls(self, event):
        """An explicit continuation card supersedes the saved setting."""
        ek = event.model.ek if event.ek_explicit else self.model.ek
        kh = event.kh if event.kh_explicit else self.cutoff
        return ek, kh

    def rebuild(self, event):
        """A change of wire kernel leaves a patch-only operator intact."""
        return self.model.n > 0 and self.controls(event) != (self.model.ek, self.cutoff)


def _point(row):
    if len(row) != 3 or not all(map(math.isfinite, row)):
        raise ValueError("invalid checkpoint point")
    return tuple(row)


def _wire(tag, radius, coords):
    points = tuple(map(_point, coords))
    if type(tag) is not int or len(points) < 2 or not 0 < radius < math.inf:
        raise ValueError("invalid checkpoint wire")
    return Wire(tag, len(points) - 1, points[0], points[-1], radius)._with_vertices(points)


def _patch(center, t1, t2, area, sign, aspect=None):
    if aspect is not None and not 0 < aspect < math.inf:
        raise ValueError("invalid checkpoint patch aspect")
    if sign not in (-1, 1) or not 0 < area < math.inf:
        raise ValueError("invalid checkpoint patch")
    return Patch(_point(center), _point(t1), _point(t2), area, sign, aspect)


def _model(record):
    # Only the explicitly listed fields can influence geometry or solve state.
    screen = record["screen"]
    model = Model(
        wires=tuple(_wire(*row) for row in record["wires"]),
        sources=(),
        f=record["frequency_mhz"],
        ground=record["ground"],
        loads=tuple(map(tuple, record["loads"])),
        ek=record["ek"],
        soil=tuple(record["soil"]),
        patches=tuple(_patch(*row) for row in record["patches"]),
        patch_connections=tuple(map(tuple, record["connections"])),
        symmetry=record["symmetry"],
        cell_patches=record["cell_patches"],
        cell_segments=record["cell_segments"],
        ge=record["ge"],
        screen=None if screen is None else RadialScreen(*screen),
    )
    if not (
        0 < model.f < math.inf
        and len(model.soil) == 2
        and all(map(math.isfinite, model.soil))
        and type(model.ek) is bool
        and model.ge in (None, -1, 0, 1)
    ):
        raise ValueError("invalid checkpoint environment")
    for i, side, patch in model.patch_connections:
        if not (1 <= i <= model.n and side in (-1, 1) and 1 <= patch <= len(model.patches) - 3):
            raise ValueError("invalid checkpoint attachment")
    return model


def save(solver, action, dialect, sampling, factors: Dense, conditions):
    """Capture the very LU used for the solve, without an extra factorization."""
    m = action.model
    size = _dimension(solver, m, sampling.parts)
    if (
        not isinstance(factors, Dense)
        or factors.lu.shape != (size, size)
        or factors.pivots.shape != (size,)
    ):
        raise ValueError("checkpoint requires one wire unknown per piece and two per patch")
    table = conditions.sommerfeld_table
    screen = m.screen
    metadata = dict(
        solver=solver,
        dialect=dialect,
        parts=sampling.parts,
        comments=action.green.comments,
        cutoff=conditions.cutoff_wavelengths,
        frequency_mhz=m.f,
        ge=m.ge,
        ground=m.ground,
        soil=m.soil,
        ek=m.ek,
        loads=m.loads,
        symmetry=m.symmetry,
        cell_segments=m.cell_segments,
        cell_patches=m.cell_patches,
        connections=m.patch_connections,
        screen=(screen.count, screen.length, screen.radius) if screen is not None else None,
        wires=[(w.tag, w.radius, tuple(vertices(w))) for w in m.wires],
        patches=[
            (p.center, p.t1, p.t2, p.area, p.sign) + ((p.aspect,) if solver == "default" else ())
            for p in m.patches
        ],
    )
    info = json.dumps(metadata, allow_nan=False, separators=(",", ":")).encode("ascii")
    grid = _frame(_grid(table, _format(dialect))) if table is not None else b""
    lu = factors.lu.detach().cpu().numpy().astype("<c16", copy=False)
    pivots = factors.pivots.detach().cpu().numpy().astype("<i4", copy=False)
    header = _HEADER.pack(_MAGIC, _version(metadata), len(info), len(grid), len(pivots))
    content = b"".join((header, info, grid, pivots.tobytes(), lu.tobytes()))
    return _decode(content + sha256(content).digest(), dialect, prepared=factors)


def _decode(data, dialect, *, prepared=None):
    if len(data) < _HEADER.size + _DIGEST:
        raise ValueError("truncated solver checkpoint")
    magic, version, info_size, grid_size, n = _HEADER.unpack_from(data)
    end = _HEADER.size + info_size
    offset = end + grid_size
    if not n or len(data) != offset + 4 * n + 16 * n * n + _DIGEST:
        raise ValueError("invalid checkpoint dimensions")
    if sha256(memoryview(data)[:-_DIGEST]).digest() != data[-_DIGEST:]:
        raise ValueError("checkpoint checksum mismatch")
    record = json.loads(data[_HEADER.size : end].decode("ascii"))
    # Normalize only verified pre-rename metadata. Keep the original bytes for
    # round trips and enforce the same equation, dimension and mesh checks.
    if magic == _LEGACY_MAGIC and record["solver"] == "modern":
        record["solver"] = "default"
    actual = record["dialect"]
    _format(actual)
    if dialect is not None and dialect != actual:
        raise ValueError("saved solver dialect mismatch")
    solver = record["solver"]
    if solver in ("galerkin", "galerkin_edges"):
        raise ValueError(f"incompatible {solver} checkpoint version {version}, rerun WG")
    if solver not in _BASE_VERSIONS:
        raise ValueError("unknown checkpoint solver")
    if version != _version(record):
        raise ValueError(f"incompatible {solver} checkpoint version {version}, rerun WG")
    m = _model(record)
    parts = tuple(record["parts"])
    if parts:
        checked_subdivisions(parts)
    if len(parts) != m.n or _dimension(solver, m, parts) != n:
        raise ValueError("saved solver mesh mismatch, rerun WG")
    cutoff = record["cutoff"]
    if cutoff is not None and not 0 < cutoff < math.inf:
        raise ValueError("invalid checkpoint cutoff")
    comments = tuple(record["comments"])
    if len(comments) > 5 or any(
        len(c) > 78 or not c.isascii() or not c.isprintable() for c in comments
    ):
        raise ValueError("invalid checkpoint comments")
    piv = np.frombuffer(data, "<i4", n, offset=offset)
    lu = np.frombuffer(data, "<c16", n * n, offset=offset + 4 * n).reshape(n, n)
    if (
        (piv < np.arange(1, n + 1)).any()
        or (piv > n).any()
        or not np.isfinite(lu).all()
        or not lu.diagonal().all()
    ):
        raise ValueError("invalid solver factors")
    # A local WG already owns these exact factors. Copy external bytes into
    # private writable storage once, only when decoding an independent file.
    factors = (
        prepared
        if prepared is not None
        else Dense(torch.from_numpy(lu.copy()), torch.from_numpy(piv.copy()))
    )
    grid = data[end:offset] or None
    if (grid is not None) != (m.ground == 2):
        raise ValueError("checkpoint ground table mismatch")
    table = read_grid(grid) if grid is not None else None
    plan = Plan(replace(m, patches=()), kh=cutoff, ground_table=table)
    geometry = plan.geometry()
    original = Geometry(*(snapshot(getattr(geometry, f.name)) for f in fields(geometry)))
    segments = tuple(
        Wire(w.tag, 1, a, b, w.radius) for w in m.wires for a, b in pairwise(vertices(w))
    )
    loading = tuple((plan.model_loads(geometry) / geometry.length).tolist()) if m.loads else ()
    return Checkpoint(
        actual,
        m,
        comments,
        original,
        segments,
        loading,
        0,
        n * n,
        1,
        data,
        grid,
        factors,
        solver,
        parts,
        cutoff,
    )


def check_method(method, saved):
    if not isinstance(saved, SavedGreen):
        raise ValueError("expected saved factors")
    owner = "nec2" if saved.native else saved.solver
    if owner != method:
        raise ValueError(f"{method} cannot import {owner} factors")


def read_green(data: bytes, *, dialect=None) -> SavedGreen:
    """Recognize the checkpoint envelope and preserve both native NGF readers."""
    if not isinstance(data, bytes):
        raise TypeError("saved factors must be bytes")
    if not data.startswith((_MAGIC, _LEGACY_MAGIC)):
        return read_native(data, dialect=dialect)
    try:
        return _decode(data, dialect)
    except (
        ArithmeticError,
        AttributeError,
        IndexError,
        KeyError,
        TypeError,
        RecursionError,
        RuntimeError,
    ) as exc:
        raise ValueError("malformed solver checkpoint") from exc
