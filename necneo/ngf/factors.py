"""NEC-2 modal LU factors, pivot conventions and matrix storage order.

WG stores factors of the physical operator in cases 1, 2 and 4. Cases 3
and 5 instead store factors of its plain transpose. The in-core records
leave the lower triangle in elimination order, while the disk format has
already permuted the lower rows and stores a final row permutation.
"""

from dataclasses import astuple, dataclass
import math

import numpy as np
import torch


@dataclass(frozen=True)
class Storage:
    """The eight MATPAR integers saved by GFOUT."""

    case: int
    blocks: int
    width: int
    last: int
    mode_blocks: int
    mode_width: int
    mode_last: int
    size: int

    @property
    def transposed(self):
        return self.case in (3, 5)

    @classmethod
    def for_job(cls, count, cell, dialect, *, reserve=True):
        """FBLOCK reserves half the array if WG triggers the first fill."""
        limit = 4000 if dialect == "fixed-bz" else 5000**2
        available = limit // 2 if reserve else limit
        total = count * cell
        if total <= available:
            return cls(1 if count == cell else 2, 1, cell, cell, 0, 0, 0, total)
        width = min(cell, limit // count)
        if cell == count:
            width = min(limit // (2 * count), available // count)
        if not width:
            raise ValueError("NGF matrix too large for the native block layout")
        blocks = (cell - 1) // width + 1
        last = cell - (blocks - 1) * width
        if cell == count:
            return cls(3, blocks, width, last, blocks, width, last, width * cell)
        if cell**2 <= available:
            return cls(4, blocks, width, last, 1, cell, cell, cell**2)
        size = min(limit // (2 * cell), available // cell)
        n = (cell - 1) // size + 1
        rem = cell - (n - 1) * size
        return cls(5, blocks, width, last, n, size, rem, size * cell)

    def validate(self, count, cell, dialect):
        for reserve in (True, False):
            expected = self.for_job(count, cell, dialect, reserve=reserve)
            # FBLOCK only initializes the mode partition entries for cases
            # 3..5. The first two cases can carry them over a job boundary.
            if self == expected or (
                self.case < 3
                and astuple(self)[:4] == astuple(expected)[:4]
                and self.size == expected.size
            ):
                return
        raise ValueError("unsupported or inconsistent NGF storage dimensions")


def modes(sections, symmetry):
    """FBLOCK coefficients, including the unused zero row/column for GR."""
    if sections == 1:
        return np.ones((1, 1), dtype="<c16")
    if symmetry > 0:
        if sections not in (2, 4, 8):
            raise ValueError("invalid NGF plane symmetry order")
        table = np.ones((1, 1), dtype="<c16")
        while len(table) < sections:
            table = np.block([[table, table], [table, -table]])
        return table
    if not symmetry or sections > 16:
        raise ValueError("invalid NGF rotational symmetry order")
    phase = 6.2831853072 / sections
    table = np.zeros((sections, sections), dtype="<c16")
    for i in range(1, sections):
        for j in range(i, sections):
            angle = phase * i * j
            table[i, j] = table[j, i] = complex(math.cos(angle), math.sin(angle))
    return table


def _effective(table):
    # CMSET and SOLVES add the first term explicitly, including mode 1.
    values = torch.tensor(table, dtype=torch.complex128)
    values[0, :] = 1
    values[:, 0] = 1
    return values


def _order(n, m, sections):
    """Gather global wire,patch order into per-cell wire,patch order."""
    wires = torch.arange(n).reshape(sections, n // sections)
    patches = torch.arange(n, n + 2 * m).reshape(sections, 2 * m // sections)
    return torch.cat((wires, patches), dim=1).flatten()


def _decompose(block, transposed):
    """Doolittle elimination with FACTR's squared-modulus, last-tie pivots."""
    a = (block.T if transposed else block).contiguous().clone()
    pivots = []
    n = len(a)
    order = list(range(n))
    for i in range(n):
        col = a[i:, i]
        magnitude = col.real.square() + col.imag.square()
        p = n - 1 - int(magnitude.flip(0).argmax())
        if a[p, i] == 0:
            raise ArithmeticError("singular NGF mode")
        pivots.append(p + 1)
        if p != i:
            # LUNSCR applies the later swaps to earlier lower columns only
            # on the disk path. Perform those swaps as we go.
            first = 0 if transposed else i
            a[[i, p], first:] = a[[p, i], first:]
            order[i], order[p] = order[p], order[i]
        a[i + 1 :, i] *= a[i, i].reciprocal()
        a[i + 1 :, i + 1 :].addcmul_(a[i + 1 :, i : i + 1], a[i : i + 1, i + 1 :], value=-1)
    if not torch.isfinite(a).all():
        raise ArithmeticError("nonfinite NGF factors")
    return a.numpy(), [j + 1 for j in order] if transposed else pivots


def pack(matrix, n, m, table, storage, dialect):
    """First-cell tests against every source, then the historical mode transform."""
    matrix = torch.as_tensor(matrix, device="cpu", dtype=torch.complex128).detach()
    sections = len(table)
    total = n + 2 * m
    cell = total // sections
    if matrix.shape != (total, total) or not torch.isfinite(matrix).all():
        raise ValueError("invalid NGF operator")
    order = _order(n, m, sections)
    block = matrix[order[:cell], :][:, order].reshape(cell, sections, cell).transpose(0, 1)
    if sections > 1:
        block = (_effective(table) @ block.reshape(sections, -1)).reshape(sections, cell, cell)
    factors, pivots = zip(*(_decompose(a, storage.transposed) for a in block), strict=True)
    # NEC2DX explicitly un-transposes each in-core mode before FACTR.
    if dialect == "free" and not storage.transposed:
        factors = tuple(a.T for a in factors)
    if storage.case < 3:
        records = (np.stack(factors, axis=1).astype("<c16", copy=False).tobytes(),)
    elif storage.case == 4:
        records = tuple(a.astype("<c16", copy=False).tobytes() for a in factors)
    else:
        records = []
        for a in factors:
            # Complete, ascending blocks of columns, followed by the same
            # blocks in reverse order. Only the last block can need padding.
            width = storage.mode_width
            chunks = []
            for first in range(0, cell, width):
                chunk = np.zeros((width, cell), dtype="<c16")
                values = a[:, first : first + width].T
                chunk[: len(values)] = values
                chunks.append(chunk.tobytes())
            records.extend(chunks)
            records.extend(reversed(chunks))
    return np.asarray(pivots), records


def _canonical(lu, indices, disk):
    """Convert each native record to LAPACK pivot and lower-triangle order."""
    pivots = []
    n = len(lu)
    if disk:
        target = [int(x) - 1 for x in indices]
        if sorted(target) != list(range(n)):
            raise ValueError("invalid NGF disk permutation")
        order = list(range(n))
        for i, row in enumerate(target):
            p = order.index(row, i)
            pivots.append(p + 1)
            order[i], order[p] = order[p], order[i]
    else:
        for i, index in enumerate(indices):
            p = int(index) - 1
            if not i <= p < n:
                raise ValueError("invalid NGF pivot index")
            if p != i:
                lu[[i, p], :i] = lu[[p, i], :i]
            pivots.append(p + 1)
    return pivots


def _unpack(reader, sections, size, storage):
    if storage.case < 3:
        raw = reader.array("<c16", (size, sections, size))
        yield from raw.transpose(1, 0, 2)
    elif storage.case == 4:
        for _ in range(sections):
            yield reader.array("<c16", (size, size))
    else:
        for _ in range(sections):
            chunks = [
                reader.array("<c16", (storage.mode_width, size)) for _ in range(storage.mode_blocks)
            ]
            for i, chunk in enumerate(reversed(chunks)):
                # The unused tail of the last block is stale workspace.
                active = storage.mode_last if i == 0 else storage.mode_width
                reverse = reader.array("<c16", chunk.shape)
                if not np.array_equal(reverse[:active], chunk[:active]):
                    raise ValueError("inconsistent reverse NGF factor blocks")
            yield np.concatenate(chunks)[:size, :].T


@dataclass(frozen=True, eq=False)
class Factors:
    """Immutable modal factor snapshots. Solves make private torch views by copy."""

    n: int
    m: int
    disk: bool
    coefficients: np.ndarray
    lu: np.ndarray
    pivots: tuple

    @classmethod
    def read(cls, reader, n, m, storage, table, indices, dialect):
        sections, size = indices.shape
        blocks = np.empty((sections, size, size), dtype="<c16")
        pivots = []
        for i, block in enumerate(_unpack(reader, sections, size, storage)):
            if not np.isfinite(block).all() or np.any(np.diag(block) == 0):
                raise ValueError("invalid NGF triangular factors")
            blocks[i] = block.T if dialect == "free" and not storage.transposed else block
            pivots.append(tuple(_canonical(blocks[i], indices[i], storage.transposed)))
        frozen = np.frombuffer(blocks.tobytes(), dtype="<c16").reshape(blocks.shape)
        coefficients = np.frombuffer(table.tobytes(), dtype="<c16").reshape(table.shape)
        return cls(n, m, storage.transposed, coefficients, frozen, tuple(pivots))

    def _tensors(self):
        return torch.tensor(self.lu), torch.tensor(self.pivots, dtype=torch.int32)

    def solve(self, rhs):
        """Apply saved factors to one or several columns without assembling A."""
        b = torch.as_tensor(rhs, dtype=torch.complex128, device="cpu")
        n = self.n + 2 * self.m
        if b.ndim not in (1, 2) or len(b) != n or not torch.isfinite(b).all():
            raise ValueError("expected finite NGF right-hand sides with one row per unknown")
        k, cell, _ = self.lu.shape
        table = _effective(self.coefficients)
        order = _order(self.n, self.m, k)
        grouped = b[order].reshape(k, -1)
        modes = (table.conj() @ grouped / k).reshape(k, cell, -1)
        lu, pivots = self._tensors()
        if self.disk:
            solved = torch.linalg.lu_solve(lu, pivots, modes.conj(), adjoint=True).conj()
        else:
            solved = torch.linalg.lu_solve(lu, pivots, modes)
        currents = table @ solved.reshape(k, -1)
        return currents.reshape(b.shape)[order.argsort()]

    def matrix(self):
        """Recover the operator represented by SOLVES, for checks and extensions."""
        p, lower, upper = torch.lu_unpack(*self._tensors())
        blocks = p @ (lower @ upper)
        if self.disk:
            blocks = blocks.transpose(-1, -2)
        k = len(blocks)
        if k == 1:
            return blocks[0]
        # The rounded FBLOCK phase makes the rotational transform only
        # approximately unitary. Invert that small transform explicitly.
        table = _effective(self.coefficients)
        inverse = torch.linalg.solve(table, torch.eye(k, dtype=table.dtype))
        full = k * torch.einsum("im,mxy,mj->ixjy", inverse.conj(), blocks, inverse)
        n = self.n + 2 * self.m
        order = _order(self.n, self.m, k).argsort()
        return full.reshape(n, n)[order][:, order]
