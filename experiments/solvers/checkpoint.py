"""Method-bound LU checkpoints for checkout solvers.

Native NGF remains the wire format for NEC-2 on the input cuts. This format
carries the original geometry and load *laws*, even when there are several
internal unknowns per reported segment. No executable object is deserialized.
"""

from dataclasses import dataclass, fields, replace
from hashlib import sha256
from itertools import pairwise
import json
import math
import struct

import numpy as np
import torch

from necneo import Model, SavedGreen, Wire, read_green as read_native
from necneo.kernels import Geometry, Plan
from necneo.kernels.arrays import snapshot
from necneo.kernels.extension import Dense
from necneo.kernels.somnec import read_grid
from necneo.model import Patch, RadialScreen
from necneo.ngf.codec import _format, _frame, _grid
from necneo.topology import vertices

from .problem import checked_subdivisions

_MAGIC = b"NECNEOLU"
_HEADER = struct.Struct("<8sIIII")  # magic, version, metadata bytes, grid bytes, LU dimension
_DIGEST = sha256().digest_size


@dataclass(frozen=True, eq=False)
class Checkpoint(SavedGreen):
    """A single frequency, original mesh, internal cuts and actual pivoted factors."""

    native = False
    solver: str
    parts: tuple[int, ...]
    cutoff: float | None

    def __reduce__(self):
        return read_green, (self.to_bytes(),)

    def matrix(self):
        permutation, lower, upper = torch.lu_unpack(self._factors.lu, self._factors.pivots)
        return permutation @ (lower @ upper)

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


def _patch(center, t1, t2, area, sign):
    if sign not in (-1, 1) or not 0 < area < math.inf:
        raise ValueError("invalid checkpoint patch")
    return Patch(_point(center), _point(t1), _point(t2), area, sign)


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


def save(solver, action, dialect, sampling, system, table):
    """Capture the very LU used for the solve, without an extra factorization."""
    m = action.model
    screen = m.screen
    metadata = dict(
        solver=solver,
        dialect=dialect,
        parts=sampling.parts,
        comments=action.green.comments,
        cutoff=system.plan.kh,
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
        patches=[(p.center, p.t1, p.t2, p.area, p.sign) for p in m.patches],
    )
    info = json.dumps(metadata, allow_nan=False, separators=(",", ":")).encode("ascii")
    grid = _frame(_grid(table, _format(dialect))) if table is not None else b""
    lu = system.factors.lu.detach().cpu().numpy().astype("<c16", copy=False)
    pivots = system.factors.pivots.detach().cpu().numpy().astype("<i4", copy=False)
    header = _HEADER.pack(_MAGIC, 1, len(info), len(grid), len(pivots))
    content = b"".join((header, info, grid, pivots.tobytes(), lu.tobytes()))
    return read_green(content + sha256(content).digest(), dialect=dialect)


def _decode(data, dialect):
    if len(data) < _HEADER.size + _DIGEST:
        raise ValueError("truncated solver checkpoint")
    _, version, info_size, grid_size, n = _HEADER.unpack_from(data)
    end = _HEADER.size + info_size
    offset = end + grid_size
    if version != 1 or not n or len(data) != offset + 4 * n + 16 * n * n + _DIGEST:
        raise ValueError("invalid checkpoint version or dimensions")
    if sha256(memoryview(data)[:-_DIGEST]).digest() != data[-_DIGEST:]:
        raise ValueError("checkpoint checksum mismatch")
    record = json.loads(data[_HEADER.size : end].decode("ascii"))
    actual = record["dialect"]
    _format(actual)
    if dialect is not None and dialect != actual:
        raise ValueError("saved solver dialect mismatch")
    solver = record["solver"]
    if solver not in ("nec2", "galerkin"):
        raise ValueError("unknown checkpoint solver")
    m = _model(record)
    parts = tuple(record["parts"])
    if parts:
        checked_subdivisions(parts)
    if len(parts) != m.n or sum(parts) + 2 * len(m.patches) != n:
        raise ValueError("saved solver mesh mismatch")
    cutoff = record["cutoff"]
    if cutoff is not None and not 0 < cutoff < math.inf:
        raise ValueError("invalid checkpoint cutoff")
    comments = tuple(record["comments"])
    if len(comments) > 5 or any(
        len(c) > 78 or not c.isascii() or not c.isprintable() for c in comments
    ):
        raise ValueError("invalid checkpoint comments")
    piv = np.frombuffer(data, "<i4", n, offset=offset).copy()
    lu = np.frombuffer(data, "<c16", n * n, offset=offset + 4 * n).reshape(n, n).copy()
    if (
        (piv < np.arange(1, n + 1)).any()
        or (piv > n).any()
        or not np.isfinite(lu).all()
        or not lu.diagonal().all()
    ):
        raise ValueError("invalid solver factors")
    factors = Dense(torch.from_numpy(lu), torch.from_numpy(piv))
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
    """Recognize the checkout envelope and preserve both native NGF readers."""
    if not isinstance(data, bytes):
        raise TypeError("saved factors must be bytes")
    if not data.startswith(_MAGIC):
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
