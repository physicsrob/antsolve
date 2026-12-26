"""First derivatives of the coupled operators on a fixed surface mesh.

Each native call returns a complex matrix or its partial derivatives. Recompute
the latter only when needed, one interacting pair at a time. Keep the solve
and observables in PyTorch so their existing differentiation rules apply.

Use reverse mode for a scalar objective or a forward tangent to predict
many measurements along one displacement. Both modes accept one physical
configuration per solve. Nested differentiation would require partials
of the native kernels beyond first order and raises NotImplementedError.
"""

import numpy as np
import torch

from . import coupling, round as circular, solid
from .types import Surface


def _snapshot(surface):
    if isinstance(surface, circular.RoundTube):
        return circular.snapshot(surface)
    if not isinstance(surface, Surface):
        raise TypeError("expected a Surface")

    def fixed(a):
        if not isinstance(a, np.ndarray):
            raise TypeError("expected fixed NumPy surface arrays")
        # Mesh construction uses immutable bytes. Other read-only views can
        # alias a writable array, so check the backing store before reusing it.
        owner = a
        while isinstance(owner, np.ndarray):
            owner = owner.base
        return a if isinstance(owner, bytes) else a.copy()

    return Surface(fixed(surface.points), fixed(surface.triangles), fixed(surface.mapping))


def _check(k, value, dtype, shape):
    if isinstance(k, torch.Tensor):
        raise TypeError("surface kernels require a fixed wavenumber as a Python float")
    if (
        not isinstance(value, torch.Tensor)
        or value.device.type != "cpu"
        or value.layout != torch.strided
        or value.dtype != dtype
        or value.shape != shape
    ):
        raise TypeError(f"expected a dense CPU {dtype} tensor with shape {shape}")


class _Operator(torch.autograd.Function):
    """Allow batches of tangents or adjoints for a single physical system."""

    @classmethod
    def vmap(cls, info, in_dims, evaluate, value):
        if in_dims[1] is not None:
            raise NotImplementedError("assemble one surface configuration at a time")
        return cls.apply(evaluate, value), None


class _Partial(_Operator):
    """Give a clear failure for nested AD, including forward-over-reverse."""

    @staticmethod
    def forward(evaluate, value):
        return evaluate(value, True)

    @staticmethod
    def setup_context(ctx, inputs, output):
        pass

    @staticmethod
    def backward(ctx, *args):
        raise NotImplementedError("surface kernels support first derivatives only")

    jvp = backward


class _Matrix(_Operator):
    """Real rigid translation or a holomorphic scalar material parameter."""

    @staticmethod
    def forward(evaluate, value):
        return evaluate(value, False)

    @staticmethod
    def setup_context(ctx, inputs, output):
        ctx.evaluate, value = inputs
        ctx.save_for_backward(value)
        ctx.save_for_forward(value)

    @staticmethod
    def backward(ctx, seed):
        (value,) = ctx.saved_tensors
        partial = _Partial.apply(ctx.evaluate, value)
        # PyTorch pairs the complex cotangent and variation by Re(g^H dy).
        # Holomorphic y(epsilon) therefore contributes y'(epsilon)^H g.
        flat = seed.reshape(-1)
        if value.is_complex():
            return None, torch.vdot(partial.reshape(-1), flat)
        return None, torch.stack([torch.vdot(d.reshape(-1), flat).real for d in partial])

    @staticmethod
    def jvp(ctx, _, tangent):
        (value,) = ctx.saved_tensors
        partial = _Partial.apply(ctx.evaluate, value)
        if value.is_complex():
            return partial * tangent
        return torch.tensordot(tangent.to(partial.dtype), partial, dims=1)


def _kernel(source):
    """Native reaction for a fixed or live shift, chosen by the source type."""
    if isinstance(source, circular.RoundTube):
        from . import mixed

        return mixed.mutual
    return coupling.mutual


def mutual(target, source, k, offset, *, dielectric=False, source_dielectric=False, order=6):
    """Reaction with a live target minus source translation, in metres."""
    _check(k, offset, torch.float64, (3,))
    target, source = _snapshot(target), _snapshot(source)
    evaluate_block = _kernel(source)
    options = {"source_dielectric": True} if source_dielectric else {}

    def evaluate(x, derivative):
        displacement = np.ascontiguousarray(x.numpy(force=True))
        block = evaluate_block(
            target,
            source,
            k,
            displacement,
            dielectric=dielectric,
            derivative=derivative,
            order=order,
            **options,
        )
        return torch.from_numpy(block)

    return _Matrix.apply(evaluate, offset)


def dielectric(surface: Surface, k, epsilon, *, order=12, loop_correction=False):
    """Transmission matrix with live material, optionally correcting static loop errors."""
    _check(k, epsilon, torch.complex128, ())
    surface = _snapshot(surface)
    options = {} if loop_correction is False else {"loop_correction": loop_correction}

    def evaluate(x, derivative):
        block = solid.matrix(surface, k, x.item(), derivative=derivative, order=order, **options)
        return torch.from_numpy(block)

    return _Matrix.apply(evaluate, epsilon)
