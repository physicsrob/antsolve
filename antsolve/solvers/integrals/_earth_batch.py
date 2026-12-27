"""Fused CPU evaluation of the tabulated Sommerfeld correction.

Torch keeps the receiver cuts and panels, so node positions and weights
stay differentiable. One compiled loop per ordered pair then replaces the
batched source integration, the testing and their replayed derivatives.
Both radius samples are always evaluated (`paired` in soil.sommerfeld).

`evaluate` returns detached values and `pullback` their first-order
vector-Jacobian product. Neither builds a graph: `_earth_cpu` owns the one
autograd node and the threads. Both entries do all their Torch and NumPy
work on the calling thread and hand only the compiled loop to `run`.

`run(call, start)` must complete `call(lo, hi)` over ranges that cover
every pair [0, len(start) - 1) exactly once before it returns, and may
spread them over threads. `start[m]` is the node count before pair m, a
cost estimate. A range assigns only the rows of its own pairs and the
slots of their nodes, which no other range holds, and reads the rest.

The compiled loops live in `_kernels.earth_batch` and index without bounds
checks. `evaluate` and `pullback` are the only entries to them, and both
check the pair shapes first. Fixed soil tables only.

Importing this module loads Numba through `_kernels`, so import it only
after `_kernels.enabled()` is true. Nothing here catches a compiler error.
The kernels compile on the first `call` of a `run`: a `run` that wants the
PyTorch fallback compiles first with `_kernels.compiled(call)`, an empty
range, as `_earth_cpu._Crew` does. The default `run` raises what Numba raises.
"""

import numpy as np
import torch

from ..sinusoidal import K, _rule
from . import table as _table
from ._kernels.earth_batch import adjoint, values
from ._kernels.earth_point import prepare
from .soil import _soil_cuts
from .windows import Pair, points


def parameters(plan, order):
    """Return `par`, the compiled constants of a fixed soil table and rule.

    `plan.sommerfeld.table` must exist and be fixed. `par` holds its own
    arrays, so no later edit of the table reaches it. Nothing is cached
    between calls. Build it once per bulk call on the calling thread and
    pass it to `evaluate` and `pullback`.
    """
    soil = plan.sommerfeld
    nodes, weights = _rule(order, torch.device("cpu"))

    def squared(x):
        # The Torch constants of table._spheres and table._stencils, bit for bit.
        return np.ascontiguousarray(x.square().numpy())

    return (
        float(soil.profile.two_pi),
        float(soil.profile.pi),
        complex(soil.u),
        complex(soil.frati),
        np.ascontiguousarray(prepare(soil.table)),
        # Explicitly CPU, whatever the default device.
        squared(torch.tensor(_table._RADII, dtype=torch.float64, device="cpu")),
        squared(torch.tensor(_table._ANGLES, dtype=torch.float64, device="cpu").tan()),
        np.ascontiguousarray(nodes.numpy(), dtype=np.float64),
        np.ascontiguousarray(weights.numpy(), dtype=np.float64),
    )


def _array(x, dtype=np.float64):
    """A C-contiguous copy-on-demand, also for expanded (zero-stride) tensors."""
    x = x.detach().resolve_conj().resolve_neg()
    return np.ascontiguousarray(x.contiguous().numpy(), dtype=dtype)


def _pairs(image):
    """Check the shapes that the unchecked loops rely on. Returns the pair count."""
    if image.j.ndim != 1:
        raise ValueError("pair j must be one-dimensional")
    n = len(image.j)
    shapes = ((n, 3), (n, 3), (n, 3), (n,), (n,), (n,))
    for name, x, shape in zip(Pair._fields, image[:-1], shapes):
        if x.shape != shape or x.dtype != torch.float64:
            raise ValueError(f"pair {name} must be float64 with shape {shape}")
    return n


def _geometry(image):
    return tuple(_array(x) for x in (image.delta, image.u, image.v, image.T, image.a))


def _nodes(owner, s, w, count):
    """Group the nodes of `points` by pair. Repeated splits leave the owners unsorted.

    Returns the checked node arrays (start, perm, s, w) of the compiled loops.
    """
    owner, s, w = _array(owner, np.int64), _array(s), _array(w)
    if owner.ndim != 1 or s.shape != owner.shape or w.shape != owner.shape:
        raise ValueError("nodes, weights and owners must share one length")
    if len(owner) and not 0 <= owner.min() <= owner.max() < count:
        raise ValueError("node owner outside the pairs")
    perm = np.ascontiguousarray(np.argsort(owner, kind="stable"), dtype=np.int64)
    start = np.zeros(count + 1, dtype=np.int64)
    np.cumsum(np.bincount(owner, minlength=count), out=start[1:])
    return start, perm, s, w


def _whole(call, start):
    """The default `run`: every pair in one loop on the calling thread."""
    call(0, len(start) - 1)


def _vjp(geometry, nodes, par, seed, run):
    n = len(geometry[0])
    if seed.shape != (n, 3, 3):
        raise ValueError("seed must be complex128 with shape [pairs, 3, 3]")
    seed = _array(seed, np.complex128)
    size = len(nodes[1])
    out = tuple(np.zeros(shape) for shape in ((n, 3), (n, 3), (n, 3), n, n, size, size))

    def call(lo, hi):
        adjoint(lo, hi, *nodes[:2], *geometry, *nodes[2:], float(K), par, seed, *out)

    run(call, nodes[0])
    return tuple(torch.from_numpy(x) for x in out)


def evaluate(image, order, par, run=_whole):
    """Detached values of the paired soil.sommerfeld for a fixed soil table.

    Returns the [pairs, 3, 3] blocks and a [pairs] bool mask. A masked pair
    is one where rounding can pick a branch at some node: a source panel
    tangent to a table surface, a Norton ray on the FBAR switch, or a radius
    sample on the threshold of its aligned shift. Its block is valid for one
    side, which need not be the side PyTorch takes, so the caller recomputes
    that pair with soil.sommerfeld and keeps it away from `pullback`. The
    mask is whatever `_kernels.earth_batch.values` flags, and is not
    recomputed here.

    The result never carries a graph. A pair that requires grad is refused
    while gradients are enabled, since its derivative would be lost: detach
    it, or call under torch.no_grad(). Derivatives come from `pullback`,
    which `_earth_cpu` wraps in its bulk autograd node.

    The caller supplies `par` from `parameters` for the same soil and order.
    """
    count = _pairs(image)
    # The same test as soil.sommerfeld. The caller excludes forward mode.
    moving = any(x.requires_grad for x in image[:-1])
    if moving and torch.is_grad_enabled():
        raise RuntimeError(
            "_earth_batch.evaluate returns detached values. Detach the pair or disable "
            "gradients, and take derivatives from pullback or the _earth_cpu node."
        )
    out = np.zeros((count, 3, 3), dtype=np.complex128)
    near = np.zeros(count, dtype=np.bool_)
    if count:
        i, s, w = points(image, order, cuts=_soil_cuts(image, True), center=True, norton=True)
        start, perm, s, w = _nodes(i, s, w, count)
        # Mirrored nodes skip their second radius sample unless an input requires grad.
        nodes = (*_geometry(image), s, w)
        kr, mirror = float(K), not moving

        def call(lo, hi):
            values(lo, hi, start, perm, *nodes, kr, par, mirror, out, near)

        run(call, start)
    return torch.from_numpy(out), torch.from_numpy(near)


def pullback(image, order, seed, par, run=_whole):
    """Real gradients for (delta, u, v, S, T, a) of a detached pair and a complex seed.

    Safe to call with gradients disabled and in inference mode. Autograd is
    enabled here only, for the receiver cuts and panels, which carry the node
    positions and weights. The caller's modes return on exit. `par` is as
    in `evaluate`. `seed` is a plain complex128 tensor of shape [pairs, 3, 3].
    Pairs masked by `evaluate` do not belong here.
    """
    count = _pairs(image)
    if not count:
        return tuple(torch.zeros_like(x) for x in image[:6])
    # Inference tensors cannot require grad, so leave that mode and copy the leaves.
    with torch.inference_mode(False), torch.enable_grad():
        leaves = tuple(x.detach().clone().requires_grad_(True) for x in image[:6])
        local = Pair(*leaves, image.j)
        # The same panels as `evaluate`.
        i, s, w = points(local, order, cuts=_soil_cuts(local, True), center=True, norton=True)
        gdelta, gu, gv, gT, ga, gs, gw = _vjp(
            _geometry(image), _nodes(i, s, w, count), par, seed, run
        )
        moved = [None] * 6
        if s.requires_grad or w.requires_grad:
            outputs = [x for x in (s, w) if x.requires_grad]
            seeds = [g for x, g in ((s, gs), (w, gw)) if x.requires_grad]
            moved = torch.autograd.grad(outputs, leaves, seeds, allow_unused=True)
        direct = (gdelta, gu, gv, None, gT, ga)
        result = []
        for leaf, x, y in zip(leaves, direct, moved):
            total = torch.zeros_like(leaf) if x is None else x
            result.append(total if y is None else total + y)
    return tuple(result)
