"""Reflected surface reactions above a planar ground interface.

The lower body blocks include self interactions. The only live parameters
are rigid translations in metres. The angular spectrum is streamed once
for the primal, then recomputed for a tangent or adjoint. The backward
pass contracts the cotangent before summing the rays, without building a
matrix of partial derivatives for each body and coordinate.
"""

from dataclasses import dataclass
from math import pi
from numbers import Integral

import numpy as np
import torch

from . import _equivalent, _ground_modes, _spectrum, gradients
from .integrals import _geometry
from .layers import _Stack
from .types import ETA, Surface

_ROWS = 512


def _runs(modes, evanescent):
    """Skip only whole runs of exact zero columns in a decaying spectrum."""
    n = modes.shape[-1]
    if not evanescent or n < 64:
        return (slice(0, n),)
    active = np.flatnonzero(modes.any(axis=(0, 1)))
    if not len(active):
        return ()
    # Retain short empty stretches to avoid many tiny matrix products.
    cuts = np.flatnonzero(np.diff(active) > 32)
    return tuple(
        slice(int(start), int(end) + 1)
        for start, end in zip(
            active[np.r_[0, cuts + 1]], active[np.r_[cuts, len(active) - 1]], strict=True
        )
    )


def _tiles(span):
    for lo in range(span.start, span.stop, _ROWS):
        yield slice(lo, min(lo + _ROWS, span.stop))


def _complete_self(matrix):
    """The opposite rays contribute the ordinary transpose, including the diagonal."""
    for rows in _tiles(slice(0, len(matrix))):
        diagonal = matrix[rows, rows]
        diagonal.add_(diagonal.T.clone())
        if rows.start:
            below, above = matrix[rows, : rows.start], matrix[: rows.start, rows]
            below.add_(above.T)
            above.copy_(below.T)


def _check_output(matrix):
    for rows in _tiles(slice(0, len(matrix))):
        if not torch.isfinite(matrix[rows]).all():
            raise ArithmeticError("nonfinite reflected surface interaction")


def _accumulate(test, trial, rows, cols, matrix):
    """Add test.T @ trial directly to the destination in row strips."""
    for span in rows:
        for r in _tiles(span):
            for c in cols:
                matrix[r, c].addmm_(test[:, r].T, trial[:, c])


def _contract(test, trial, rows, cols, seed):
    """One bilinear contraction per mode using PyTorch's complex adjoint convention."""
    out = test.new_zeros(len(test))
    for span in rows:
        for r in _tiles(span):
            for c in cols:
                temp = trial[:, c] @ seed[r, c].mH
                out += temp.mul_(test[:, r]).sum(dim=1)
    return out.reshape(-1, 2).sum(dim=1)


def _phase(batch, k):
    """Logarithmic phase derivative of a source. Flip x and y for a receiver."""
    return 1j * k * np.column_stack((batch.u[:, None] * batch.d, -batch.mu))


def _weights(batch, k, eps):
    reflect, _ = _spectrum.fresnel(eps, batch.mu)
    scale = (1j if batch.evanescent else 1.0) * (ETA * k * k / (4 * pi))
    weight = reflect * (scale * batch.weights[:, None])
    # A is the downward transform at the opposite azimuth. The TE vector
    # reverses and p- becomes p+. There is no complex conjugation here.
    weight[:, 0] *= -1
    return weight


def _pair(
    modes, batch, weight, phase, i, j, *, result=None, tangent=None, seed=None, magnetic_test=False
):
    """Return the shift contraction for a VJP or accumulate a primal or tangent."""
    x, rows = modes[i]
    y, cols = modes[j]
    if not rows or not cols:
        return None
    if tangent is not None:
        # The phase contains horizontal separation and the sum of heights.
        delta = tangent[j] - tangent[i]
        delta[2] = tangent[j, 2] + tangent[i, 2]
        if not delta.any():
            return None
        weight = weight * (phase @ delta)[:, None]
    opposite = batch.opposite
    if i == j and seed is None:
        # At opposite azimuth the product is the transpose. Evaluate one
        # representative, then add its transpose once after all batches.
        keep = np.flatnonzero(opposite > np.arange(len(opposite)))
        y, weight, opposite = y[keep], weight[keep], opposite[keep]
    receiver = x[opposite]
    receiver *= weight[:, :, None]
    if magnetic_test:
        # In a cotangent contraction apply the receiving sign directly to
        # the test transform, avoiding a signed copy of the dense seed.
        receiver[:, :, x.shape[-1] // 2 :] *= -1
    test = torch.from_numpy(receiver.reshape(-1, x.shape[-1]))
    trial = torch.from_numpy(y.reshape(-1, y.shape[-1]))
    if seed is None:
        _accumulate(test, trial, rows, cols, result)
        return None
    # For a non-symmetric seed evaluate both rays so we never need a
    # full-sized symmetrized copy of the matrix cotangent.
    scalar = _contract(test, trial, rows, cols, seed)
    return (torch.from_numpy(phase).T @ scalar).real


@dataclass(frozen=True)
class _Problem:
    bodies: tuple
    k: float
    eps: complex | _Stack | None
    order: int
    pairs: tuple
    metals: int

    def _shifts(self, positions):
        shifts = positions.numpy(force=True).copy()
        # The plane is invariant under a common horizontal translation.
        # Subtract it before taking phases, even if the absolute offset is large.
        shifts[:, :2] -= shifts[0, :2].copy()
        _spectrum.validate(self.bodies, self.k, self.eps, shifts, self.order)
        return shifts

    def _products(self, shifts):
        if self.eps == 1:
            return
        for batch in _spectrum.batches(self.bodies, self.k, self.eps, shifts, self.order):
            weight = _weights(batch, self.k, self.eps)
            phase = _phase(batch, self.k)
            modes = []
            for body, shift in zip(self.bodies, shifts, strict=True):
                b = _ground_modes.transform(body, self.k, shift, batch, self.order)
                if len(modes) >= self.metals:
                    b = _equivalent.downward(b)
                modes.append((b, _runs(b, batch.evanescent)))
            for p, (i, j) in enumerate(self.pairs):
                yield p, (modes, batch, weight, phase, i, j)

    def evaluate(self, positions, direction=None):
        shifts = self._shifts(positions)
        batched = direction is not None and direction.ndim == 3
        lanes = len(direction) if batched else 1
        if direction is not None:
            direction = direction.numpy(force=True).reshape(lanes, len(shifts), 3)
        widths = tuple(b.n if i < self.metals else 2 * b.n for i, b in enumerate(self.bodies))
        matrices = tuple(
            positions.new_zeros((lanes, widths[i], widths[j]), dtype=torch.complex128)
            for i, j in self.pairs
        )
        for p, args in self._products(shifts):
            for lane in range(lanes):
                tangent = None if direction is None else direction[lane]
                _pair(*args, result=matrices[p][lane], tangent=tangent)
        for (i, j), block in zip(self.pairs, matrices, strict=True):
            for matrix in block:
                if i == j:
                    _complete_self(matrix)
                if i >= self.metals:
                    # Before S=diag(+1,-1) acts on the receiver the self
                    # product is symmetric. Flipping M rows earlier would
                    # instead negate the source columns of opposite rays.
                    matrix[self.bodies[i].n :].neg_()
                _check_output(matrix)
        return matrices if batched else tuple(block[0] for block in matrices)

    def adjoint(self, positions, *seeds):
        shifts = self._shifts(positions)
        sample = next((s for s in seeds if s is not None), None)
        batched = sample is not None and sample.ndim == 3
        lanes = len(sample) if batched else 1
        result = positions.new_zeros((lanes, *positions.shape))
        for p, args in self._products(shifts):
            if seeds[p] is None:
                continue
            i, j = self.pairs[p]
            for lane in range(lanes):
                seed = seeds[p][lane] if batched else seeds[p]
                grad = _pair(*args, seed=seed, magnetic_test=i >= self.metals)
                if grad is None:
                    continue
                if i != j:
                    result[lane, j, :2] += grad[:2]
                    result[lane, i, :2] -= grad[:2]
                result[lane, i, 2] += grad[2]
                result[lane, j, 2] += grad[2]
        _check_output(result)
        return result if batched else result[0]


class _First(torch.autograd.Function):
    """Wrap each recomputation in a first-order-only autograd call."""

    @staticmethod
    def forward(evaluate, positions, *values):
        return evaluate(positions, *values)

    @staticmethod
    def setup_context(ctx, inputs, output):
        pass

    @staticmethod
    def backward(ctx, *args):
        raise NotImplementedError("surface kernels support first derivatives only")

    jvp = backward

    @staticmethod
    def vmap(info, in_dims, evaluate, positions, *values):
        if in_dims[1] is not None:
            raise NotImplementedError("assemble one surface configuration at a time")
        # Expose batches of directions or seeds, without stacking the
        # resulting matrices a second time or repeating the mode transforms.
        args = []
        for value, dim in zip(values, in_dims[2:], strict=True):
            if value is not None:
                value = (
                    value.movedim(dim, 0)
                    if dim is not None
                    else value.expand(info.batch_size, *value.shape)
                )
            args.append(value)
        result = _First.apply(evaluate, positions, *args)
        return result, (0,) * len(result) if isinstance(result, tuple) else 0


class _Reactions(torch.autograd.Function):
    @staticmethod
    def forward(problem, positions):
        return problem.evaluate(positions)

    @staticmethod
    def setup_context(ctx, inputs, output):
        ctx.problem, positions = inputs
        ctx.set_materialize_grads(False)
        ctx.save_for_backward(positions)
        ctx.save_for_forward(positions)

    @staticmethod
    def backward(ctx, *seeds):
        (positions,) = ctx.saved_tensors
        return None, _First.apply(ctx.problem.adjoint, positions, *seeds)

    @staticmethod
    def jvp(ctx, _, direction):
        (positions,) = ctx.saved_tensors
        return _First.apply(ctx.problem.evaluate, positions, direction)

    @staticmethod
    def vmap(info, in_dims, problem, positions):
        if in_dims[1] is not None:
            raise NotImplementedError("assemble one surface configuration at a time")
        result = _Reactions.apply(problem, positions)
        return result, (None,) * len(result)


def blocks(bodies, k, eps, shifts, order, *, solids=0):
    """Lower-triangular reflected reactions in ohms, including self blocks.

    eps is a fixed substrate permittivity, a stack of layers at this
    frequency or None for a perfect plane. Keep all bodies above z=0.
    Each live rigid translation in shifts is a CPU float64 three-vector.
    The final solids entries are closed surfaces with currents [J,M/ETA]
    and tests [-E,-ETA H]. Material properties inside the solids enter
    only their direct interior operators.
    """
    if not bodies or len(shifts) != len(bodies):
        raise ValueError("expected one translation for each reflecting body")
    if (
        isinstance(solids, bool)
        or not isinstance(solids, Integral)
        or not 0 <= solids <= len(bodies)
    ):
        raise ValueError("invalid number of solids in ground assembly")
    metals = len(bodies) - int(solids)
    for shift in shifts:
        gradients._check(k, shift, torch.float64, (3,))
    fixed = tuple(gradients._snapshot(body) for body in bodies)
    for i, body in enumerate(fixed):
        if isinstance(body, Surface):
            # Bound native indices before allocating even the air case,
            # which never evaluates any mode transforms.
            _geometry(body, i >= metals)
        elif i >= metals:
            raise ValueError("ground assembly requires a closed surface for each solid")
    pairs = tuple((i, j) for i in range(len(fixed)) for j in range(i + 1))
    problem = _Problem(fixed, k, eps, order, pairs, metals)
    matrices = _Reactions.apply(problem, torch.stack(tuple(shifts)))
    return dict(zip(pairs, matrices, strict=True))
