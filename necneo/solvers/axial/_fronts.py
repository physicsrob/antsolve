"""Direct solution by eliminating the interiors of rectangular cell groups.

A node can be eliminated as soon as every cell using it is in the group.
Carry only the remaining interface matrix and load to the parent group.
No ordering of physical unknowns or assumption of positive definiteness is
required. The two traces on metal can have distinct connectivity.
"""

from dataclasses import dataclass
from numbers import Integral

import numpy as np
import torch


def _split(r, z):
    """Bisect the longer side of a rectangle of cells."""
    if r.stop - r.start < z.stop - z.start:
        mid = (z.stop + z.start) // 2
        return (r, slice(z.start, mid)), (r, slice(mid, z.stop))
    mid = (r.stop + r.start) // 2
    return (slice(r.start, mid), z), (slice(mid, r.stop), z)


@dataclass
class _Group:
    patch: tuple[slice, slice]
    inside: torch.Tensor  # field labels of nodes eliminated at this step
    size: int  # assembled interface plus interior size
    where: tuple[torch.Tensor, ...]  # leaf cell positions or two child interfaces
    children: tuple

    def storage(self):
        """Sum of squared front sizes, largest dense block and group count."""
        size = (self.size + 1) ** 2
        total, peak, count = size, size, 1
        for child in self.children:
            n, block, groups = child.storage()
            total, peak, count = total + n, max(peak, block), count + groups
        return total, peak, count

    def eliminate(self, rhs, elements):
        # Last row and column collect constrained nodes. Cells have zero
        # there on recovery. A point source is inserted just once, when
        # eliminating its node, even if it lies on many cell boundaries.
        a = rhs.new_zeros((self.size + 1, self.size + 1))
        b = rhs.new_zeros(self.size)
        recovery = []
        if self.children:
            for child, slots in zip(self.children, self.where, strict=True):
                update, load, lift = child.eliminate(rhs, elements)
                a.index_put_((slots[:, None], slots[None, :]), update, accumulate=True)
                b.index_add_(0, slots, load)
                recovery.append(lift)
        else:
            (slots,) = self.where
            a.index_put_(
                (slots[:, :, None], slots[:, None, :]), elements(*self.patch), accumulate=True
            )
        a = a[: self.size, : self.size]
        n = len(self.inside)
        reduced = a[n:, n:]
        if not n:
            return reduced, b, (None, recovery)
        # Eliminate all known forcing and every interface column together.
        # The matrix is complex symmetric under an ordinary transpose.
        r = torch.cat((-a[:n, n:], (b[:n] + rhs[self.inside])[:, None]), dim=1)
        lift = torch.linalg.solve(a[:n, :n], r)
        transfer = a[n:, :n] @ lift
        return reduced + transfer[:, :-1], b[n:] - transfer[:, -1], (lift, recovery)

    def recover(self, data, external, result):
        lift, children = data
        if lift is not None:
            values = lift[:, -1] + lift[:, :-1] @ external
            result.append((self.inside, values))
            external = torch.cat((values, external))
        for child, slots, record in (
            zip(self.children, self.where, children, strict=True) if self.children else ()
        ):
            child.recover(record, external[slots], result)


def _partition(cells, counts, r, z):
    if max(r.stop - r.start, z.stop - z.start) <= 3:
        labels = cells[r, z].reshape(-1, cells.shape[2])
        children = ()
        keys, inv, weights = np.unique(labels.ravel(), return_inverse=True, return_counts=True)
    else:
        left, right = [_partition(cells, counts, *p) for p in _split(r, z)]
        children = left[0], right[0]
        keys, inv = np.unique(np.concatenate((left[1], right[1])), return_inverse=True)
        weights = np.bincount(inv, weights=np.concatenate((left[2], right[2])))
    # Label 0 represents a prescribed zero field. All unused slots map
    # to one trailing row that is discarded before elimination.
    complete = weights == counts[keys]
    interior = np.flatnonzero(complete & (keys != 0))
    boundary = np.flatnonzero(~complete & (keys != 0))
    order = np.concatenate((interior, boundary))
    where = np.full(len(keys), len(order), np.int64)
    where[order] = np.arange(len(order))
    indices = torch.from_numpy(where[inv])
    if children:
        slots = indices[: len(left[1])], indices[len(left[1]) :]
    else:
        slots = (indices.reshape(labels.shape),)
    group = _Group((r, z), torch.from_numpy(keys[interior]), len(order), slots, children)
    return group, keys[boundary], weights[boundary]


def _guard(estimate, largest, limit_bytes, max_matrix_bytes):
    for name, limit, size in (
        ("limit_bytes", limit_bytes, estimate),
        ("max_matrix_bytes", max_matrix_bytes, largest),
    ):
        if isinstance(limit, bool) or not isinstance(limit, Integral) or limit <= 0:
            raise ValueError(f"{name} must be a positive integer")
        if size > limit:
            raise ValueError(
                f"meridian solve needs an estimated {size} bytes, exceeding {name}={limit}"
            )


def preflight(shape, degree, limit_bytes, max_matrix_bytes, *, port_size=0):
    # Reject oversized meshes before materializing even the connectivity.
    nr, nz = shape
    cells = ((nr - 1) // degree) * ((nz - 1) // degree)
    matrix = 16 * max(nr * nz, 36 * (degree + 1) ** 4, port_size**2)
    base = 512 * nr * nz + 128 * (degree + 1) ** 2 * cells + (2 << 20)
    base += 16 * 12 * port_size**2  # dense line modes and their work arrays
    _guard(
        base, matrix, limit_bytes, max_matrix_bytes if max_matrix_bytes is not None else limit_bytes
    )
    return base


def solve(cells, rhs, elements, base, limit_bytes, max_matrix_bytes, *, boundary=None):
    counts = np.bincount(cells.ravel())
    if boundary is not None:
        # Retain the entire aperture as the last interface. Its dense
        # modal operator would otherwise couple disjoint meridian groups.
        port, operator = boundary
        counts[port] += 1
    root, interface, _ = _partition(
        cells, counts, slice(0, cells.shape[0]), slice(0, cells.shape[1])
    )
    # Budget the assembled fronts, LU factors, interface maps, reverse
    # derivatives and workspace for the largest dense operation. Include
    # the graph even when solving for fixed material.
    total, peak, groups = root.storage()
    _guard(
        base + 16 * (5 * total + 10 * peak) + 32768 * groups,
        16 * peak,
        limit_bytes,
        max_matrix_bytes if max_matrix_bytes is not None else limit_bytes,
    )
    matrix, load, steps = root.eliminate(rhs, elements)
    result = []
    trace = rhs.new_empty(0)
    if boundary is not None:
        # A flush shoulder can cap the inner part of the coax. Its PEC
        # underside has zero normal derivative. Those radial nodes see
        # only the line operator, with no contribution from above.
        covered = len(port) - len(interface)
        if covered < 0 or not len(interface) or not np.array_equal(interface, port[covered:]):
            raise ArithmeticError("missing or unordered port nodes")
        if covered:
            matrix = torch.nn.functional.pad(matrix, (covered, 0, covered, 0))
            load = torch.nn.functional.pad(load, (covered, 0))
        idx = torch.from_numpy(port)
        aperture = torch.linalg.solve(matrix + operator, load + rhs[idx])
        result.append((idx, aperture))
        trace = aperture[covered:]
    root.recover(steps, trace, result)
    indices, values = zip(*result, strict=True)
    return rhs.new_zeros(rhs.shape).index_copy_(0, torch.cat(indices), torch.cat(values))
