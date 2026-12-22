"""NEC-2 FACGF and SOLGF on an existing factored structure.

A is the saved operator. New unknowns include replacement source columns
for old segments whose endpoint connections changed. Each replacement has
one extra test that forces the original coefficient to zero. This keeps
the saved LU intact even when attaching wires at a multiple junction.
"""

from dataclasses import dataclass
from typing import Protocol

import torch


class Factor(Protocol):
    def solve(self, rhs: torch.Tensor) -> torch.Tensor:
        """Apply the inverse to a vector or a matrix of column drives."""
        ...


@dataclass(frozen=True)
class Dense:
    lu: torch.Tensor
    pivots: torch.Tensor

    @classmethod
    def factor(cls, matrix):
        return cls(*torch.linalg.lu_factor(matrix))

    def solve(self, rhs):
        if rhs.ndim == 1:
            return torch.linalg.lu_solve(self.lu, self.pivots, rhs[:, None])[:, 0]
        return torch.linalg.lu_solve(self.lu, self.pivots, rhs)

    def matrix(self):
        """Reconstruct the original operator without exposing stored LU data."""
        permutation, lower, upper = torch.lu_unpack(self.lu, self.pivots)
        return permutation @ (lower @ upper)


@dataclass(frozen=True)
class Partition:
    old: tuple[int, ...]
    added: tuple[int, ...]
    replaced: tuple[int, ...]
    suppressed: tuple[int, ...] = ()

    @property
    def size(self):
        return len(self.added) + len(self.replaced) + len(self.suppressed)

    @classmethod
    def from_plan(cls, plan, model, saved):
        # Solves order all wire columns before all surface columns. Added
        # wires displace the saved surface columns in the combined ordering.
        count = saved.n
        old = tuple(range(count)) + tuple(range(model.n, model.n + 2 * len(saved.patches)))
        added = tuple(range(count, model.n)) + tuple(
            range(model.n + 2 * len(saved.patches), model.unknowns)
        )
        changed = set()
        for j, _, _ in plan.conn:
            changed.update(torch.nonzero(j[:count] >= count).flatten().tolist())
        changed.update(
            i - 1 for i, _, p in model.patch_connections if i <= count and p > len(saved.patches)
        )
        suppressed = tuple(
            model.n + 2 * (patch - 1) + component
            for patch in model.suppressed_patches
            for component in (0, 1)
        )
        return cls(old, added, tuple(sorted(changed)), suppressed)


@dataclass(frozen=True)
class Blocks:
    indices: Partition
    b: torch.Tensor
    c: torch.Tensor
    d: torch.Tensor

    @classmethod
    def from_columns(cls, indices, old_rows, new_rows):
        """Use M[old, added + replaced] and M[added, :] to build B, C, D."""
        add, changed = indices.added, indices.replaced
        c = new_rows[:, list(indices.old)]
        d = new_rows[:, list(add + changed)]
        constrained = changed + indices.suppressed
        if constrained:
            # The original copy of each replaced coefficient is constrained
            # to zero. The added tests have zero right hand side.
            positions = {idx: k for k, idx in enumerate(indices.old)}
            cols = [positions[j] for j in constrained]
            c[:, cols] = 0
            selectors = c.new_zeros((len(cols), len(indices.old)))
            selectors[range(len(cols)), cols] = 1
            if indices.suppressed:
                # SUBPH retains the old patch ID. Two multipliers remove its
                # original test equations, with no replacement at that ID.
                old_rows = torch.cat((old_rows, selectors[len(changed) :].T), dim=1)
                d = torch.cat((d, d.new_zeros(len(add), len(indices.suppressed))), dim=1)
            c = torch.cat((c, selectors))
            d = torch.cat((d, d.new_zeros(len(cols), indices.size)))
        return cls(indices, old_rows, c, d)

    @classmethod
    def from_matrix(cls, indices, matrix):
        rows = list(indices.old)
        cols = list(indices.added + indices.replaced)
        return cls.from_columns(indices, matrix[rows][:, cols], matrix[list(indices.added)])

    @classmethod
    def wires(cls, indices, plan, geometry, basis, loads, tile=64):
        """Compute only the added and modified wire interactions."""
        columns = plan.idx[list(indices.added + indices.replaced)]

        def rows(selected, columns=None):
            ids = plan.idx[list(selected)]
            return torch.cat(
                [
                    plan.block(geometry, basis, group, "legacy", loads, columns=columns)
                    for group in ids.split(tile)
                ]
            )

        return cls.from_columns(indices, rows(indices.old, columns), rows(indices.added))

    def factor(self, saved: Factor):
        response = saved.solve(self.b)
        lu, pivots = torch.linalg.lu_factor(self.d - self.c @ response)
        return Extension(self.indices, saved, self.c, response, lu, pivots)


@dataclass(frozen=True)
class Extension:
    indices: Partition
    saved: Factor
    c: torch.Tensor
    response: torch.Tensor
    lu: torch.Tensor
    pivots: torch.Tensor

    def solve(self, rhs):
        if rhs.ndim == 1:
            return self.solve(rhs[:, None])[:, 0]
        old = list(self.indices.old)
        added = list(self.indices.added)
        replaced = list(self.indices.replaced)
        if rhs.ndim != 2 or rhs.shape[0] != len(old) + len(added):
            raise ValueError("wrong drive dimensions for extended operator")
        x = self.saved.solve(rhs[old])
        drive = torch.cat((rhs[added], rhs.new_zeros(self.indices.size - len(added), rhs.shape[1])))
        y = torch.linalg.lu_solve(self.lu, self.pivots, drive - self.c @ x)
        result = torch.empty_like(rhs)
        result[old] = x - self.response @ y
        result[added + replaced] = y[: len(added) + len(replaced)]
        if self.indices.suppressed:
            result[list(self.indices.suppressed)] = 0
        return result
