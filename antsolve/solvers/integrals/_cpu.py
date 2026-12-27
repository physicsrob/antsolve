"""Shared eligibility checks and worker budget for compiled CPU integrals."""

import os

import torch


def worker_count() -> int:
    """Cap workers by Torch's thread budget and this process's CPU affinity."""
    try:
        available = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        available = os.cpu_count() or 1
    return min(6, torch.get_num_threads(), available)


def transformed(tensors) -> bool:
    """Detect torch.func transforms, including wrapped inputs."""
    try:
        functorch = torch._C._functorch
        return functorch.peek_interpreter_stack() is not None or any(
            functorch.is_functorch_wrapped_tensor(x) for x in tensors
        )
    except (AttributeError, RuntimeError, TypeError):
        return True


def batched(tensors) -> bool:
    """Detect legacy vmap tensors used by batched VJPs and vectorized Jacobians."""
    try:
        probe = torch._C._functorch.is_legacy_batchedtensor
        return any(probe(x) for x in tensors)
    except (AttributeError, RuntimeError, TypeError):
        return True


def eligible(tensors) -> bool:
    """Accept plain strided CPU doubles without tracing or AD transforms."""
    tensors = tuple(tensors)
    # Tensor subclasses include fake tensors and can override dispatch.
    if any(type(x) is not torch.Tensor for x in tensors):
        return False
    try:
        if torch.compiler.is_compiling() or torch.jit.is_tracing():
            return False
        if transformed(tensors) or batched(tensors):
            return False
        unpack = torch.autograd.forward_ad.unpack_dual
        return all(
            x.dtype == torch.float64
            and x.device.type == "cpu"
            and x.layout == torch.strided
            and unpack(x).tangent is None
            for x in tensors
        )
    except (AttributeError, RuntimeError, TypeError):
        return False
