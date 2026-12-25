"""Extend a saved wire factor after GF joins or changes the structure."""

from dataclasses import dataclass, replace
from fractions import Fraction
from functools import cached_property
from itertools import accumulate, pairwise
from typing import Protocol

import torch

from ..kernels import links
from ..kernels.extension import Blocks, Dense, Factor, Partition
from ..model import Model
from ..topology import vertices
from . import ends, surfaces
from .resources import check_restart


class _Saved(Factor, Protocol):
    model: Model
    parts: tuple[int, ...]


def _ends(model):
    """Compare each end separately so a cut segment needs only one replacement."""
    ends = {}
    for neighbors, sides, others in links(model):
        for i in sides.nonzero()[0]:
            ends.setdefault((int(i), int(sides[i])), []).append((int(neighbors[i]), int(others[i])))
    return ends


def _segments(model):
    # GE may split a saved span at a new junction. Compare the original
    # intervals by ID, independently of how those spans are now grouped.
    for wire in model.wires:
        for a, b in pairwise(vertices(wire)):
            yield a, b, wire.radius


def _support(model, elements):
    """Every expansion containing one of these elementary source segments."""
    columns = set(elements)
    if elements:
        for neighbors, sides, _ in links(model):
            columns.update(int(i) for i in sides.nonzero()[0] if neighbors[i] in elements)
    return columns


@dataclass(frozen=True)
class _Lift:
    """Give retired tests zero drive and discard their placeholder rows."""

    factor: Factor
    retired: int
    size: int
    copies: tuple[int, ...] = ()

    def solve(self, rhs):
        if rhs.ndim not in (1, 2) or rhs.shape[0] != self.size:
            raise ValueError("wrong drive dimensions for extended operator")
        if self.copies:
            indices = list(self.copies)
            solution = self.factor.solve(torch.cat((rhs, rhs[indices])))
            result = solution[: self.size].clone()
            result[indices] = solution[self.size :]
            return result
        zeros = rhs.new_zeros((self.retired, *rhs.shape[1:]))
        return self.factor.solve(torch.cat((rhs, zeros)))[: self.size]


@dataclass(frozen=True)
class _Active:
    """Eliminate both components of a deleted patch when rebuilding a system."""

    rows: torch.Tensor
    factor: Factor

    def solve(self, rhs):
        active = self.factor.solve(rhs[self.rows])
        return torch.zeros_like(rhs).index_copy(0, self.rows, active)


def _pieces(model, cells):
    """Identify a physical subinterval even if another tip has gained or lost knots."""
    for i, (span, n) in enumerate(zip(_segments(model), cells.parts, strict=True)):
        widths = cells.widths[i] if i in cells.widths else (Fraction(1, n),) * n
        for a, b in pairwise(accumulate(widths, initial=0)):
            yield i, span, a, b


def _refined(model, cells):
    """For connectivity only. All interior knots have exactly two neighbours."""
    offsets = tuple(accumulate(cells.counts, initial=0))
    wires = tuple(
        replace(w, n=sum(cells.parts[i:j]))
        for w, (i, j) in zip(model.wires, pairwise(offsets), strict=True)
    )
    return replace(
        model, wires=wires, patch_connections=surfaces.contacts(cells, model.patch_connections)
    )


def _retained(old, full, original, cells):
    """Match each saved trial *and* test to the same physical support."""
    prior = ends.for_model(old, original)
    index = {p: j for j, p in enumerate(_pieces(full, cells))}
    mapping = [index.get(p) for p in _pieces(old, prior)]
    left, right = _refined(old, prior), _refined(full, cells)
    before, after = _ends(left), _ends(right)

    def agrees(i, j):
        if j is None:
            return False
        for side in (-1, 1):
            previous = {(mapping[k], end) for k, end in before.get((i, side), ())}
            if previous != set(after.get((j, side), ())):
                return False
        return True

    kept = [j if agrees(i, j) else None for i, j in enumerate(mapping)]
    # An EK source or an attached patch also depends on the neighbour's
    # endpoint classification. Include each test that touches a changed piece.
    changed = {i for i, j in enumerate(kept) if j is None}
    if full.ek:
        changed = _support(left, changed)
    contacts = set()
    faces = set()
    offsets = tuple(accumulate(prior.parts, initial=0))
    for i, side, first in set(old.patch_connections) ^ set(full.patch_connections):
        if i <= old.n:
            contacts.add(offsets[i - 1] if side < 0 else offsets[i] - 1)
        faces.update(range(first, first + 4))
    for i in changed | _support(left, contacts):
        kept[i] = None
    for k, patch in enumerate(old.patches):
        j = right.n + 2 * k
        retire = (
            patch != full.patches[k] or k + 1 in faces
        ) and k + 1 not in full.suppressed_patches
        kept.extend((None, None) if retire else (j, j + 1))
    return kept


def _border(saved, full, cells, matrix, limit):
    """Use the old factor for the unchanged block, even if a tip became a join."""
    size = len(matrix)
    kept = _retained(saved.model, full, saved.parts, cells)
    retired = kept.count(None)
    # A suppressed patch keeps its original report ID and zero coefficients.
    n = sum(cells.parts)
    deleted = tuple(n + 2 * (p - 1) + i for p in full.suppressed_patches for i in (0, 1))
    placeholders = tuple(range(size, size + retired))
    free = iter(placeholders)
    old = tuple(next(free) if j is None else j for j in kept)
    added = tuple(sorted(set(range(size)) - set(old)))
    indices = Partition(old, added, (), placeholders + deleted)
    if not indices.size:
        return saved
    check_restart(len(old), len(added), indices.size, limit)
    # Retired rows have no couplings. The suppression multipliers remove
    # their equations without modifying the saved factor.
    lookup = [0 if j is None else j for j in kept]
    b = matrix[:, list(added)][lookup]
    b[[i for i, j in enumerate(kept) if j is None]] = 0
    rows = matrix[list(added)]
    if retired:
        rows = torch.cat((rows, rows.new_zeros((len(added), retired))), 1)
    factor = Blocks.from_columns(indices, b, rows).factor(saved)
    return _Lift(factor, retired, size) if retired else factor


@dataclass(frozen=True)
class Reuse:
    """An original factor and a continuation in report-interval numbering."""

    saved: _Saved
    model: Model
    rebuild: bool = False

    def __post_init__(self):
        old = self.saved.model
        if (
            old.n != len(self.saved.parts)
            or old.n > self.model.n
            or len(old.patches) > len(self.model.patches)
        ):
            raise ValueError("continuation must retain the saved intervals and patch IDs")
        if not self.rebuild and old.ek != self.model.ek and old.n:
            raise ValueError("continuation cannot change the saved extended kernel")
        removed = self.model.suppressed_patches
        if len(set(removed)) != len(removed) or any(
            not 1 <= p <= len(old.patches) for p in removed
        ):
            raise ValueError("only distinct saved patch IDs may be suppressed")

    @cached_property
    def _changes(self):
        old = self.saved.model
        offsets = tuple(accumulate(self.saved.parts, initial=0))
        moved = set()
        for i, (before, after) in enumerate(zip(_segments(old), _segments(self.model))):
            if before != after:
                moved.update(range(offsets[i], offsets[i + 1]))

        before, after = _ends(old), _ends(self.model)
        rewired = {
            offsets[i] if side < 0 else offsets[i + 1] - 1
            for i, side in before.keys() | after.keys()
            if i < old.n and before.get((i, side)) != after.get((i, side))
        }
        return moved, rewired

    @property
    def unchanged(self):
        old = self.saved.model
        return (
            not self.rebuild
            and self.model.n == old.n
            and self.model.patches == old.patches
            and set(self.model.patch_connections) == set(old.patch_connections)
            and not self.model.suppressed_patches
            and not any(self._changes)
        )

    def _partition(self, wire, parts):
        old, full = self.saved.model, self.model
        n, count = wire.n, sum(self.saved.parts)
        size = n + 2 * len(full.patches)
        moved, rewired = self._changes
        changed = rewired | _support(wire, moved)
        if full.ek:
            # A bend, radius step or multiple junction changes the EK mask
            # of a source element. Adjacent bases also radiate from it.
            changed = _support(wire, changed)

        split = n + 2 * len(old.patches)
        prior = tuple(range(count)) + tuple(range(n, split))
        added = tuple(range(count, n)) + tuple(range(split, size))

        def tangents(patch):
            j = n + 2 * (patch - 1)
            return j, j + 1

        deleted = tuple(i for p in full.suppressed_patches for i in tangents(p))
        rows = set(moved)
        for p, face in enumerate(old.patches, 1):
            if face != full.patches[p - 1]:
                rows.update(tangents(p))

        # The integrated contact correction uses the entire end-current
        # functional. It can change a neighboring column even for a new wire.
        offsets = tuple(accumulate(parts, initial=0))
        contacts = set()
        for i, side, first in set(old.patch_connections) ^ set(full.patch_connections):
            contacts.add(offsets[i - 1] if side < 0 else offsets[i] - 1)
            for p in range(first, min(first + 4, len(old.patches) + 1)):
                rows.update(tangents(p))
        rows.update(i for i in contacts if i < count)
        rows.difference_update(deleted)

        # Collocation can usually replace a source column alone. For a
        # changed test, suppress the old row and column and append a copy
        # of both. Slice only the border of this conceptual lifted matrix.
        copies = tuple(sorted(rows))
        columns = tuple(sorted(i for i in changed if i < count and i not in rows))
        extra = tuple(range(size, size + len(copies)))
        indices = Partition(prior, added + extra, columns, deleted + copies)
        return indices, copies, added + copies

    def assemble(self, system):
        """Fill once with the continuation's own basis and kernel."""
        return system._assemble()

    def factor(self, system, matrix) -> Factor:
        old, full = self.saved.model, self.model
        parts = system.sampling.parts
        wire = system.plan.m
        n = wire.n
        size = n + 2 * len(full.patches)
        internal = system.cells.parts if system.integrated else parts
        if parts[: old.n] != self.saved.parts or len(parts) != full.n or sum(internal) != n:
            raise ValueError("continuation must retain the saved wire subdivisions")
        if matrix.shape != (size, size):
            raise ValueError("wrong dimensions for extended operator")
        if self.unchanged:
            return self.saved
        if self.rebuild or (
            system.integrated
            and old.n
            and old.patches
            and (
                system.patch_grid_changed(old, self.saved.parts)
                or (
                    # A new rectangle in a contact plane changes the wire
                    # reaction even when the touching wire itself is unchanged.
                    bool(old.patch_connections or full.patch_connections)
                    and old.patches != full.patches
                )
            )
        ):
            if not full.suppressed_patches:
                return Dense.factor(matrix)
            keep = torch.ones(size, device=matrix.device, dtype=torch.bool)
            for patch in full.suppressed_patches:
                first = n + 2 * (patch - 1)
                keep[first : first + 2] = False
            rows = keep.nonzero().flatten()
            return _Active(rows, Dense.factor(matrix[rows][:, rows]))

        if system.integrated:
            return _border(self.saved, full, system.cells, matrix, system.max_matrix_bytes)
        indices, copies, border = self._partition(wire, parts)
        b = matrix[:, list(border + indices.replaced)][list(indices.old)]
        new_rows = matrix[list(border)][:, list(range(size)) + list(copies)]
        factor = Blocks.from_columns(indices, b, new_rows).factor(self.saved)
        return _Lift(factor, 0, size, copies) if copies else factor
