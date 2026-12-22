"""Optional PyTorch CPU operator for the wire matrix, with a tensor pullback.

Only matrix assembly crosses the narrow C ABI. The graph includes the
geometry and basis, excitation, material loading, linear solve and fields.
No NumPy view of user tensors or Python solver callback is used.
"""

from dataclasses import dataclass

import torch
from torch import Tensor

from .native import library
from .quadrature import SIX
from .wire import Algebra, Geometry, Plan, SegmentOperator

NODES = torch.tensor(list(zip(*SIX)), dtype=torch.float64, device="cpu")


def pack(g, basis):
    segments = torch.cat((g.center, g.direction, g.length[:, None], g.radius[:, None]), -1)
    source = torch.stack([group[0] for group in basis])
    weights = torch.stack([torch.stack(group[1:], -1) for group in basis])
    return segments, source, weights


@torch.library.custom_op("antsolve::wire_fill", mutates_args=(), device_types="cpu")
def wire_fill(
    segments: Tensor, source: Tensor, weights: Tensor, order: int, workers: int
) -> Tensor:
    """Segments (N,8), basis source (K,N) and coefficients (K,N,3)."""
    if (
        any(
            t.device.type != "cpu" or t.layout != torch.strided for t in (segments, source, weights)
        )
        or segments.dtype != torch.float64
        or weights.dtype != torch.float64
        or source.dtype != torch.int64
        or segments.ndim != 2
        or segments.shape[1] != 8
        or source.ndim != 2
        or source.shape[1] != segments.shape[0]
        or weights.shape != (*source.shape, 3)
        or not 0 < segments.shape[0] <= 40000
        or not 0 < source.shape[0]
        or order not in (0, 6)
        or not 1 <= workers <= 64
    ):
        raise ValueError("Invalid CPU wire operator arguments")
    n = segments.shape[0]
    src = source.flatten()
    if int(src.min()) < 0 or int(src.max()) >= n:
        raise ValueError("Invalid basis index")
    if not torch.isfinite(segments).all() or not (segments[:, 6:] > 0).all():
        raise ValueError("Invalid wire geometry")
    # The native kernel iterates sources, then accumulates into their target
    # columns. Sort stably for deterministic accumulation at junctions.
    perm = src.argsort(stable=True)
    cols = perm.remainder(n).contiguous()
    rowptr = torch.cat((src.new_zeros(1), src.bincount(minlength=n).cumsum(0)))
    w = weights.reshape(-1, 3)[perm].contiguous()
    seg = segments.resolve_neg().contiguous()
    result = torch.empty((n, n), device="cpu", dtype=torch.complex128)
    library().assemble(
        n, order, workers, *(v.data_ptr() for v in (NODES, seg, rowptr, cols, w, result))
    )
    if not torch.isfinite(result).all():
        raise ArithmeticError("Nonfinite matrix from wire operator")
    return result


@wire_fill.register_fake
def _fake(segments, source, weights, order, workers):
    return segments.new_empty((segments.shape[0], segments.shape[0]), dtype=torch.complex128)


def _save(ctx, inputs, output):
    segments, source, weights, order, _ = inputs
    ctx.save_for_backward(segments, source, weights)
    ctx.order = order


def _restore(segments, source, weights):
    g = Geometry(segments[:, :3], segments[:, 3:6], segments[:, 6], segments[:, 7], None)
    basis = [(indices, *coeff.unbind(-1)) for indices, coeff in zip(source, weights, strict=True)]
    return g, basis


def pullback(segments, source, weights, order, upstream, rows=32):
    """Reevaluate row tiles with the shared tensor formulas for first derivatives."""
    n = segments.shape[0]
    kernel = SegmentOperator(Algebra("cpu"), torch.arange(n, device="cpu"))
    dg, dw = torch.zeros_like(segments), torch.zeros_like(weights)
    for i in range(0, n, rows):
        subset = slice(i, i + rows)

        def block(seg, w):
            g, b = _restore(seg, source, w)
            return kernel.block(g, b, subset, order or "legacy")

        _, vjp = torch.func.vjp(block, segments, weights)
        a, b = vjp(upstream[subset])
        dg = dg + a
        dw = dw + b
    return dg, dw


# Adaptive subdivision has data-dependent loop exits. Keep its tensor VJP
# inside an operator so compiler capture never has to speculate about them.
@torch.library.custom_op("antsolve::wire_vjp", mutates_args=(), device_types="cpu")
def wire_vjp(
    segments: Tensor, source: Tensor, weights: Tensor, order: int, upstream: Tensor
) -> tuple[Tensor, Tensor]:
    with torch.inference_mode(False), torch.enable_grad():
        # First derivatives only. Release each tile graph before constructing the next.
        dg, dw = pullback(segments.detach(), source, weights.detach(), order, upstream.detach())
    return dg.contiguous(), dw.contiguous()


@wire_vjp.register_fake
def _fake_vjp(segments, source, weights, order, upstream):
    return segments.new_empty(segments.shape), weights.new_empty(weights.shape)


def _backward(ctx, upstream):
    segments, source, weights = ctx.saved_tensors
    dg, dw = wire_vjp(segments, source, weights, ctx.order, upstream)
    return dg, None, dw, None, None


wire_fill.register_autograd(_backward, setup_context=_save)


def cpu_plan(model, *, workers=1, accelerate=True):
    """One CPU plan for a single historical solve. Select the fill per model."""
    use_op = accelerate and model.ground == -1 and not model.ek
    return Plan(model, "cpu", fill=Fused(workers) if use_op else None)


@dataclass(frozen=True)
class Fused:
    """Pass as Plan(..., device="cpu", fill=Fused(workers=4))."""

    workers: int = 1

    def __call__(self, p, g, basis, order, tile, loads):
        if (
            p.alg.xp is not torch
            or p.m.ground != -1
            or p.m.ek
            or p.kh != 1.0
            or p.uniform
            or order not in ("legacy", 6)
            or g.center.ndim != 2
            or g.center.device.type != "cpu"
        ):
            raise ValueError(
                "Single CPU thin-wire free-space system with legacy or 6-point integration required"
            )
        seg, idx, weights = pack(g, basis)
        z = wire_fill(seg, idx, weights, 0 if order == "legacy" else order, self.workers)
        if loads is not None:
            # Load contributions live only on the supports of the local basis.
            val = -(loads / g.length)[idx] * (weights[..., 0] + weights[..., 2])
            z = z.index_put((idx, p.idx.expand_as(idx)), val.to(z.dtype), accumulate=True)
        return z
