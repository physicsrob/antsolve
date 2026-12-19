"""Project large wire grids in tiles, retaining only the final dense operator.

A local pair has nine reactions. Each touches only the splines meeting
those two intervals. Restrict each tile to that support before scattering
into the one-coefficient-per-interval matrix. A spline can straddle a tile
edge, so the output tiles overlap and their contributions must add.
"""

from dataclasses import dataclass

import torch

from .. import sinusoidal
from . import cylinder, pairs
from .source import SCALE

_MIN_SIZE = 2048
_TILE = 256


def eligible(plan, g):
    """The direct kernel is reciprocal after averaging the two wire radii.

    At a radius change within a junction the charge traces also need an
    endpoint correction. Leave that case to the full assembly, as well as
    explicit current-element switches, lossy ground and differentiable work.
    """
    if plan.n < _MIN_SIZE or plan.ground not in (-1, 1) or plan.kh is not None:
        return False
    for x in (g.length, g.radius, g.direction, g.center):
        if x.requires_grad or torch.autograd.forward_ad.unpack_dual(x).tangent is not None:
            return False
    return all(torch.equal(g.radius[j], g.radius) for j, _, _ in plan.conn)


def _sparse(i, j, values, shape):
    indices = torch.stack((i, j))
    return torch.sparse_coo_tensor(
        indices, values, shape, device=i.device, check_invariants=True
    ).coalesce()


def basis(plan, g):
    """Store the local functions and mean-current map without any n² arrays."""
    n = plan.n
    rows, terms = zip(*sinusoidal.pieces(plan, g), strict=True)
    i = torch.cat(rows)
    j = plan.idx.repeat(len(rows))
    values = torch.cat(terms).to(torch.complex128)
    # Remove only exact padding. This path has no active derivatives.
    keep = values.ne(0).any(1)
    i, j, values = i[keep], j[keep], values[keep]
    h = sinusoidal.K * g.length / 2
    means = values[:, 0] + values[:, 2] * sinusoidal.sinc_minus_one(h)[i]
    local = (3 * i[:, None] + plan.idx.new_tensor([0, 1, 2])).flatten()
    trial = _sparse(local, j.repeat_interleave(3), values.flatten(), (3 * n, n))
    return trial, _sparse(i, j, means, (n, n))


@dataclass(frozen=True)
class _Tile:
    intervals: torch.Tensor
    basis: torch.Tensor
    test: torch.Tensor


def _tiles(plan, trial):
    row, col = trial.indices()
    for ids in plan.idx.split(_TILE):
        start = 3 * ids[0]
        count = len(ids) * 3
        keep = (row >= start) & (row < start + count)
        basis, index = torch.unique(col[keep], return_inverse=True)
        test = _sparse(index, row[keep] - start, trial.values()[keep], (len(basis), count))
        yield _Tile(ids, basis, test)


def _reactions(plan, g, left, right):
    """Use the same oriented pairs, image and static correction as the full map."""
    a, b = left.intervals, right.intervals
    if left is right:
        row, col = torch.triu_indices(len(a), len(a), device=a.device)
    else:
        row = torch.arange(len(a), device=a.device).repeat_interleave(len(b))
        col = torch.arange(len(b), device=b.device).repeat(len(a))
    i, j = a[row], b[col]
    local = plan.voltage.new_zeros((len(a), len(b), 3, 3))
    for image in (False, True) if plan.ground == 1 else (False,):
        forward, reverse = pairs.ordered(g, i, j, image=image)
        local[row, col] += (-SCALE if image else SCALE) * ((forward + reverse) / 2)
        u, v, delta = cylinder.correction(g, i, j, image=image, extended=plan.ek)
        if delta is not None:
            local[u - a[0], v - b[0]] += delta
    if left is right:
        # Transpose without conjugation. Include reciprocity on self blocks.
        k = torch.arange(len(a), device=a.device)
        local[k, k] = (local[k, k] + local[k, k].mT) / 2
        local[col, row] = local[row, col].mT
    return local.transpose(1, 2).reshape(3 * len(a), 3 * len(b))


def assemble(plan, g, trial):
    tiles = tuple(_tiles(plan, trial))
    matrix = plan.voltage.new_zeros((plan.n, plan.n))
    for k, left in enumerate(tiles):
        i = left.basis
        for right in tiles[k:]:
            j = right.basis
            h = _reactions(plan, g, left, right)
            # All spline coefficients are real, stored as complex for the solve.
            tested = torch.sparse.mm(left.test, h)
            block = torch.sparse.mm(right.test, tested.mT).mT
            matrix[i[:, None], j] += block
            if left is not right:
                matrix[j[:, None], i] += block.mT
    return matrix
