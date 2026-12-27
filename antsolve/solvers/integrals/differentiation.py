"""Differentiate analytical reactions and large sampled soil corrections."""

import torch


class _Reaction(torch.autograd.Function):
    """Use a first-variation graph when available, else differentiate the full integral."""

    generate_vmap_rule = True

    @staticmethod
    def forward(recompute, value, *coordinates):
        return value.view_as(value)

    @staticmethod
    def setup_context(ctx, inputs, output):
        ctx.recompute = inputs[0]
        ctx.save_for_backward(*inputs[2:])
        ctx.save_for_forward(*inputs[2:])

    @staticmethod
    def backward(ctx, seed):
        if ctx.needs_input_grad[1] and not torch.is_grad_enabled():
            # Ordinary reverse mode follows the existing first-variation graph.
            return None, seed, *([None] * len(ctx.saved_tensors))
        if torch.is_inference_mode_enabled():
            # torch.func needs normal tensors. Leaving inference mode turns
            # grad mode on, and it was off.
            with torch.inference_mode(False), torch.no_grad():
                return _Reaction.backward(ctx, seed)
        # Higher derivatives and soil tiles use independent local coordinates
        # so linked ends, lengths and radii receive each partial exactly once.
        _, pullback = torch.func.vjp(ctx.recompute, *ctx.saved_tensors)
        return None, None, *pullback(seed)

    @staticmethod
    def jvp(ctx, _, tangent, *motions):
        if ctx.needs_input_grad[1]:
            return tangent.view_as(tangent)
        return torch.func.jvp(ctx.recompute, ctx.saved_tensors, motions)[1]


def reaction(fast, complete, *coordinates):
    """Keep the primal fixed across AD modes and support differentiating a slope.

    The parallel primitive is linearized in relative tilt. Similarly, the
    short moment formulas retain their value and first variation only.
    Forward AD can be nested without warning. Use the differentiable
    formula for its tangent and for any subsequent derivative.
    """
    if any(torch.autograd.forward_ad.unpack_dual(x).tangent is not None for x in coordinates):
        value = fast(*(x.detach() for x in coordinates))
        full = complete(*coordinates)
        return value + (full - full.detach())
    value = fast(*coordinates)
    if value.requires_grad:
        return _Reaction.apply(complete, value, *coordinates)
    return value


def replay(evaluate, value, *coordinates):
    """Recompute derivatives of a detached value from the original coordinates."""
    return _Reaction.apply(evaluate, value, *coordinates)
