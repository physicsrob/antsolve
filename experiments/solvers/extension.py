"""Extend an existing checkout factor after GF joins or changes the structure."""

from dataclasses import dataclass
from functools import cached_property
from itertools import accumulate, pairwise
from typing import Protocol

import torch

from necneo.kernels import links
from necneo.kernels.extension import Blocks, Dense, Factor, Partition
from necneo.model import Model
from necneo.topology import vertices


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
    """Copy changed tests to the border and recover their new unknowns."""

    factor: Factor
    copies: tuple[int, ...]
    size: int

    def solve(self, rhs):
        if rhs.ndim not in (1, 2) or rhs.shape[0] != self.size:
            raise ValueError("wrong drive dimensions for extended operator")
        indices = list(self.copies)
        solution = self.factor.solve(torch.cat((rhs, rhs[indices])))
        result = solution[: self.size].clone()
        result[indices] = solution[self.size :]
        return result


@dataclass(frozen=True)
class _Active:
    """Eliminate both components of a deleted patch when rebuilding a system."""

    rows: torch.Tensor
    factor: Factor

    def solve(self, rhs):
        active = self.factor.solve(rhs[self.rows])
        return torch.zeros_like(rhs).index_copy(0, self.rows, active)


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

    def _partition(self, wire, parts, integrated, retested):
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
        if integrated:
            changed.update(_support(wire, contacts | retested))
            rows.update(i for i in changed if i < count)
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
        if parts[: old.n] != self.saved.parts or len(parts) != full.n or sum(parts) != n:
            raise ValueError("continuation must retain the saved wire subdivisions")
        if matrix.shape != (size, size):
            raise ValueError("wrong dimensions for extended operator")
        if self.unchanged:
            return self.saved
        retested = set()
        if system.integrated and old.n and not self.rebuild:
            retested = system._retested(old, self.saved.parts)
        if self.rebuild or (retested and len(retested) == sum(self.saved.parts)):
            if not full.suppressed_patches:
                return Dense.factor(matrix)
            keep = torch.ones(size, device=matrix.device, dtype=torch.bool)
            for patch in full.suppressed_patches:
                first = n + 2 * (patch - 1)
                keep[first : first + 2] = False
            rows = keep.nonzero().flatten()
            return _Active(rows, Dense.factor(matrix[rows][:, rows]))

        indices, copies, border = self._partition(wire, parts, system.integrated, retested)
        b = matrix[:, list(border + indices.replaced)][list(indices.old)]
        new_rows = matrix[list(border)][:, list(range(size)) + list(copies)]
        factor = Blocks.from_columns(indices, b, new_rows).factor(self.saved)
        return _Lift(factor, copies, size) if copies else factor
