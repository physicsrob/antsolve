"""Threaded CPU bridge for the tabulated Sommerfeld correction.

`assembly._ground` calls `blocks` with a worker count for a large fixed
soil. One bulk autograd node maps every image pair to its [N, 3, 3] block
through the compiled loops of `_earth_batch`. Numba is imported only for an
eligible call, and only inside `_kernels`. Any other call returns None and
the caller continues with the PyTorch quadrature of `soil.sommerfeld`.

The compiler is optional. Without Numba, with NUMBA_DISABLE_JIT, or when
Numba fails to load or to compile the value kernel, `blocks` returns None.
When the pullback kernel fails to compile in backward, every live row
replays the PyTorch quadrature on the frozen table. Only the empty kernel
call of `_kernels.compiled` catches a compiler error, so an error of a
pair, of PyTorch or of a seed still raises. No failure is remembered.

Each call copies the soil table once on the calling thread, into a frozen
plan for `soil.sommerfeld` and into the compiled constants. Forward and
backward of that call use only these, and backward keeps the worker count
of its forward.

The calling thread does all PyTorch work, one batch of `_CHUNK` pairs at a
time. Only the compiled loops of a batch are shared, between that thread
and at most workers - 1 others, which one forward or one compiled backward
starts and joins (`_Crew`).

The compiled loops report every pair in which rounding can decide a branch
of the quadrature: a source panel tangency, the FBAR switch or the aligned
shift of a radius sample. Those pairs keep the PyTorch quadrature as a
whole, in value and in every derivative.

A plain first derivative runs the compiled pullback on the other pairs.
Every other backward pass replays the PyTorch quadrature at the same order
and on the same rows: derivatives of derivatives, batched
(is_grads_batched), transformed and forward-mode seeds, and seeds that are
not dense CPU complex128.
"""

import copy
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from threading import Lock
from types import SimpleNamespace

import torch

from ...kernels import somnec
from . import _cpu, soil
from .windows import Pair

_CHUNK = 16384  # pairs per batch, prepared in PyTorch on the calling thread
_PARTS = 4  # compiled ranges per thread and batch, taken on demand
_GRAIN = 256  # least pairs per range worth a thread
_TILE = 128  # pairs per tile of the PyTorch quadrature

_dual = torch.autograd.forward_ad.unpack_dual


def _plain(x, dtype):
    """A dense CPU tensor without tangent, torch.func transform or vmap.

    Exactly torch.Tensor, as in `_cpu.eligible`: a subclass can override dispatch.
    """
    return (
        type(x) is torch.Tensor
        and x.dtype == dtype
        and x.device.type == "cpu"
        and x.layout == torch.strided
        and not _cpu.transformed((x,))
        and not _cpu.batched((x,))
        and _dual(x).tangent is None
    )


def _frozen(plan):
    """A stand-in plan for soil.sommerfeld, which reads plan.sommerfeld only.

    Its table holds detached copies, so no later edit of the live table
    reaches it, whichever alias makes it. The live plan is left as it is.
    """
    field = copy.copy(plan.sommerfeld)
    regions = tuple(q.detach().resolve_conj().resolve_neg().clone() for q in field.table.regions)
    field.table = somnec.GroundTable(field.table.epsc, regions)
    return SimpleNamespace(sommerfeld=field)


class _Crew:
    """Run one compiled loop over pair ranges, here and on up to workers - 1 threads.

    One crew serves one forward or one compiled backward, hence one kernel,
    one batch at a time. It is the `run` of `_earth_batch`: `call(lo, hi)`
    is a nogil loop that only assigns to the slots of its own pairs, and
    `start` counts the nodes before each pair. The threads never touch
    PyTorch. They start on demand and idle between batches.

    The first batch compiles the kernel on the calling thread and raises
    `_kernels.Unavailable` when Numba cannot, before any pair is computed.

    Every thread, this one included, pops ranges from one queue, so each
    range runs once and a batch completes with however many threads exist.
    A batch returns after every tracked future has ended, and raises the
    first failure of a range. On any exceptional exit the queue is emptied
    and `__exit__` joins the threads, so none outlives the crew.
    """

    def __init__(self, workers):
        self.spare = workers - 1
        self.pool = None
        self.warm = False

    def __enter__(self):
        return self

    def __exit__(self, *error):
        if self.pool is not None:
            self.pool.shutdown(wait=True, cancel_futures=True)

    def _spans(self, start):
        """Ranges of about equal node count, several per thread to even out near pairs."""
        count = len(start) - 1
        parts = min(_PARTS * (self.spare + 1), count // _GRAIN) if self.spare else 1
        if parts <= 1:
            return [(0, count)]
        total = int(start[-1])
        cuts = start.searchsorted([total * k // parts for k in range(1, parts)]).tolist()
        marks = sorted({0, count, *(min(cut, count) for cut in cuts)})
        return list(zip(marks, marks[1:]))

    def __call__(self, call, start):
        if not self.warm:
            from ._kernels import compiled

            # An empty range on this thread alone, so a compiler failure is
            # `Unavailable` before any pair runs or any thread starts.
            compiled(call)
            self.warm = True
        spans = self._spans(start)
        if len(spans) < 2:
            call(*spans[0])
            return
        if self.pool is None:
            self.pool = ThreadPoolExecutor(max_workers=self.spare, thread_name_prefix="earth-cpu")
        todo, futures, gate = deque(spans), [], Lock()

        def drain():
            # A pop hands each range to one thread only.
            while True:
                try:
                    span = todo.popleft()
                except IndexError:
                    return
                call(*span)

        def admitted(slot):
            # Only a request whose future this batch tracks may take ranges.
            with gate:
                if slot >= len(futures):
                    return
            drain()

        try:
            with gate:
                for slot in range(min(self.spare, len(spans) - 1)):
                    try:
                        future = self.pool.submit(admitted, slot)
                    except RuntimeError:
                        # No new thread is allowed. A request this refusal
                        # left queued has no future, so it takes no range.
                        # Later batches keep to the threads that exist.
                        self.spare = slot
                        break
                    futures.append(future)
            drain()
            for future in futures:
                future.result()
        finally:
            # After a failure or an interrupt, no thread starts another range.
            todo.clear()


def _values(batch, par, frozen, image, order, workers):
    """Blocks of a detached image, and the mask of rows that keep the PyTorch quadrature.

    Those rows are recomputed here by `soil.sommerfeld` on the frozen table.
    """
    count = len(image.j)
    chunks = []
    with torch.no_grad():
        with _Crew(workers) as run:
            for lo in range(0, count, _CHUNK):
                part = image.select(slice(lo, min(lo + _CHUNK, count)))
                chunks.append(batch.evaluate(part, order, par, run))
        out, near = (torch.cat(x) for x in zip(*chunks, strict=True))
        exact = near.nonzero().flatten()
        for tile in exact.split(_TILE) if len(exact) else ():
            out[tile] = soil.sommerfeld(frozen, image.select(tile), order=order, paired=True)
    return out, near


def _split(rows, near):
    """Live rows of the compiled pullback and of the replay, from the forward mask.

    None stands for every row in the first place and for no row in the second.
    """
    if not near.any():
        return rows, None
    # On the device of the mask, whatever the default device.
    live = torch.arange(len(near), device=near.device) if rows is None else rows
    slow = near[live]
    return live[~slow], live[slow] if slow.any() else None


def _scatter(grads, rows, saved):
    """Restore the original row order around the other rows, which stay zero.

    Only out-of-place calls with plain tensor arguments, which also take a
    seed with a hidden batch dimension.
    """
    if rows is None:
        return grads
    return tuple(torch.zeros_like(x).index_copy(0, rows, g) for x, g in zip(saved, grads))


def _first(batch, par, saved, order, rows, seed, workers):
    """Compiled first derivatives of the given live rows, zero elsewhere."""
    image = Pair(*(x.detach() for x in saved))
    count = len(image.j) if rows is None else len(rows)
    if not count:
        # Every live row keeps the PyTorch quadrature.
        return tuple(torch.zeros_like(x) for x in image[:6])
    chunks = []
    with _Crew(workers) as run:
        for lo in range(0, count, _CHUNK):
            hi = min(lo + _CHUNK, count)
            pick = slice(lo, hi) if rows is None else rows[lo:hi]
            chunks.append(batch.pullback(image.select(pick), order, seed[pick], par, run))
    return _scatter(tuple(torch.cat(x) for x in zip(*chunks, strict=True)), rows, saved)


def _replay(frozen, saved, order, rows, seed):
    """Differentiable PyTorch pullback of the given rows, zero elsewhere.

    Every argument is an independent local coordinate, and the result stays
    differentiable in the saved inputs and the seed.
    """
    if torch.is_inference_mode_enabled():
        # torch.func needs normal tensors. Leaving inference mode turns
        # grad mode on, and it was off.
        with torch.inference_mode(False), torch.no_grad():
            return _replay(frozen, saved, order, rows, seed)
    evaluate = partial(soil.sommerfeld, frozen, order=order, paired=True)
    if seed.layout != torch.strided:
        seed = seed.to_dense()
    live = (seed, *saved)
    if rows is not None:
        live = tuple(x.index_select(0, rows) for x in live)
    grads = []
    for cut, *coordinates, j in zip(*(x.split(_TILE) for x in live), strict=True):

        def recompute(*coordinates, j=j):
            return evaluate(Pair(*coordinates, j))

        _, pullback = torch.func.vjp(recompute, *coordinates)
        grads.append(pullback(cut))
    return _scatter(tuple(torch.cat(x) for x in zip(*grads, strict=True)), rows, saved)


class _Blocks(torch.autograd.Function):
    """All soil blocks as one node. Backward recomputes from the saved pair."""

    @staticmethod
    def forward(ctx, delta, u, v, S, T, a, j, frozen, order, rows, workers, par):
        from . import _earth_batch as batch

        ctx.save_for_backward(delta, u, v, S, T, a, j)
        image = Pair(*(x.detach() for x in (delta, u, v, S, T, a, j)))
        # Few moving intervals leave mostly fixed rows, which repeat in a
        # periodic structure. Identical detached rows then share one value and
        # one flag, as on the tensor path. Backward keeps every row of its own.
        few = rows is not None and 4 * len(rows) < len(j)
        if few:
            first, restore = image.distinct_images()
            image = image.select(first)
        out, near = _values(batch, par, frozen, image, order, workers)
        if few:
            out, near = out[restore], near[restore]
        # `par` and `frozen` hold the soil table of this call for both rules,
        # and the row split keeps each pair on the rule of its value.
        ctx.extra = frozen, order, rows, _split(rows, near), workers, par
        return out

    @staticmethod
    def backward(ctx, seed):
        frozen, order, rows, (fast, slow), workers, par = ctx.extra
        saved = ctx.saved_tensors
        need = ctx.needs_input_grad
        # Decide before any NumPy conversion, which would drop a graph, a
        # tangent or a hidden batch dimension without notice.
        compiled = (
            not torch.is_grad_enabled()  # else create_graph=True
            and _plain(seed, torch.complex128)
            and seed.shape == (len(saved[-1]), 3, 3)
            and _cpu.eligible(saved[:-1])
        )
        grads = None
        if compiled:
            from . import _earth_batch as batch
            from ._kernels import Unavailable

            try:
                grads = _first(batch, par, saved, order, fast, seed, workers)
            except Unavailable:
                # The pullback kernel did not compile, and no row was
                # computed. Every live row takes the frozen tensor rule below.
                pass
            else:
                if slow is not None:
                    # Disjoint rows, each zero outside its own, so the sum merges them.
                    rest = _replay(frozen, saved, order, slow, seed)
                    grads = tuple(g + h for g, h in zip(grads, rest, strict=True))
        if grads is None:
            grads = _replay(frozen, saved, order, rows, seed)
        # j and the five settings take no gradient.
        return (*(g if need[k] else None for k, g in enumerate(grads)), *([None] * 6))


def blocks(plan, image, order, paired, ids, active_intervals=None, *, workers):
    """Return the [len(ids), 3, 3] soil blocks, or None to use the PyTorch path.

    Only the paired radius samples are compiled, which is all that assembly
    requests. `workers` is the positive number of threads that share the
    compiled loops, this one included. No pair also means None, and so does
    a Numba that is missing, disabled or unable to load or compile.
    """
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive int")
    field = plan.sommerfeld
    if not paired or field is None or plan.kh is not None:
        return None
    # Real double strided CPU coordinates and plain indices, outside any
    # transform, vmap or dual level.
    if not _cpu.eligible(image[:-1]) or not _plain(image.j, torch.int64):
        return None
    if not image.j.numel():
        return None
    if field.table is None:
        # First use, as in Sommerfeld.correction, which the PyTorch path would run now.
        field.table = field._checked(somnec.generate(*field.soil, field.frequency))
    # A variable soil differentiates the table itself. One moving region
    # sends the whole table to the PyTorch path.
    regions = field.table.regions
    if not all(_plain(q, torch.complex128) and not q.requires_grad for q in regions):
        return None
    # `_kernels` itself imports no Numba. `enabled` does, with the kernels.
    from ._kernels import Unavailable, enabled

    if not enabled():
        return None
    from . import _earth_batch as batch

    # Copy the table once, before any thread starts. Every batch of this call
    # and its backward read these copies only.
    frozen = _frozen(plan)
    par = batch.parameters(frozen, order)
    active = torch.is_grad_enabled() and any(x.requires_grad for x in image[:-1])
    rows = None
    if active and active_intervals is not None:
        # A pair is fixed only when neither of its intervals can move.
        n = plan.n
        live = active_intervals[ids // n] | active_intervals[ids % n]
        if not live.all():
            rows = live.nonzero().flatten()
            active = bool(len(rows))
    try:
        if not active:
            still = Pair(*(x.detach() for x in image))
            return _values(batch, par, frozen, still, order, workers)[0]
        return _Blocks.apply(*image, frozen, order, rows, workers, par)
    except Unavailable:
        # The value kernel did not compile, which `_kernels.compiled` has
        # reported. Nothing was computed, so the PyTorch path takes the call.
        return None
