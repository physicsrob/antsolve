"""Warm CPU measurements for an impedance-matching step on existing wire decks."""

import argparse
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter
import weakref

import torch
from torch.utils.checkpoint import checkpoint

from antsolve import parse_program
from antsolve.compat import simulate, wire_plan

# Move nonzero coordinates outwards along one axis. This preserves each
# contact on the folded driver of the six-element NBS antenna.
CASES = (
    ("models/yagi.nec", 2),
    ("nbs/free/yagi_06.nec", 1),
    ("models/horizontal_g0.nec", 0),
    ("models/horizontal_g2.nec", 0),
)


def _loss(z):
    return abs((z - 50) / (z + 50)) ** 2


def _deck_value(text, axis, shift):
    lines = []
    for line in text.splitlines():
        if line.startswith("GW"):
            fields = line.split()
            for k in (3 + axis, 6 + axis):
                v = float(fields[k])
                fields[k] = f"{v + shift * ((v > 0) - (v < 0)):.12g}"
            line = " ".join(fields)
        lines.append(line)
    (result,) = simulate("\n".join(lines) + "\n").results
    (z,) = result.impedances
    return _loss(z)


def _checkpoint_matrix(plan, g, basis):
    # These four examples have no loads. Reuse the standard matrix blocks
    # on the reverse pass, without changing integration or observation order.
    if plan.m.loads:
        raise ValueError("this experiment needs unloaded wires")
    pieces = [
        checkpoint(
            plan.block,
            g,
            basis,
            slice(i, i + 64),
            "legacy",
            use_reentrant=False,
            preserve_rng_state=False,
        )
        for i in range(0, plan.n, 64)
    ]
    return torch.cat(pieces, -2)


def _forward(plan, axis, replay):
    start = perf_counter()
    x = plan.starts.new_zeros((), requires_grad=True)
    shift = x * (torch.arange(3) == axis)
    g = plan.geometry(
        starts=plan.starts + shift * plan.starts.sign(),
        ends=plan.ends + shift * plan.ends.sign(),
    )
    rhs = plan.rhs(g)
    basis = plan.basis(g)
    prepared = perf_counter()
    matrix = _checkpoint_matrix(plan, g, basis) if replay else plan.assemble(g, basis)
    filled = perf_counter()
    coeff = torch.linalg.solve(matrix, rhs[..., None])[..., 0]
    solved = perf_counter()
    a, _, c = plan.currents(g, basis, coeff)
    (feed,) = plan.feeds
    loss = _loss(plan.voltage[feed] / (a + c)[feed])
    return loss, x, (start, prepared, filled, solved, perf_counter())


def _step(plan, axis, replay):
    loss, x, times = _forward(plan, axis, replay)
    (slope,) = torch.autograd.grad(loss, x)
    times = (*times, perf_counter())
    durations = [1000 * (b - a) for a, b in zip(times, times[1:])]
    durations.append(1000 * (times[-1] - times[0]))
    return loss.item(), slope.item(), durations


def _retained(plan, axis, replay):
    """Total unique live storage saved for backward after the forward pass."""
    refs = []

    def pack(value):
        handle = value.detach()
        refs.append(weakref.ref(handle))
        return handle

    with torch.autograd.graph.saved_tensors_hooks(pack, lambda x: x):
        loss, _, _ = _forward(plan, axis, replay)
    live = {}
    for ref in refs:
        tensor = ref()
        if tensor is not None:
            storage = tensor.untyped_storage()
            live[storage.data_ptr()] = storage.nbytes()
    del loss
    return sum(live.values())


def measure(name, axis, repeats):
    text = (Path(__file__).resolve().parents[1] / "benchmarks" / name).read_text()
    plan = wire_plan(parse_program(text))
    h = 1e-5
    low, center, high = (_deck_value(text, axis, x) for x in (-h, 0, h))
    estimate = (high - low) / (2 * h)
    # Alternate order after one warm-up of each path. Memory probes are separate.
    rows = {False: [], True: []}
    expected = None
    for trial in range(repeats + 1):
        for replay in ((False, True) if trial % 2 == 0 else (True, False)):
            value, slope, durations = _step(plan, axis, replay)
            if not math.isclose(value, center, rel_tol=1e-9, abs_tol=1e-12):
                raise ArithmeticError((name, "objective", center, value))
            if not math.isclose(slope, estimate, rel_tol=1e-5, abs_tol=1e-7):
                raise ArithmeticError((name, "derivative", estimate, slope))
            if trial:
                rows[replay].append(durations)
            if expected is None:
                expected = (value, slope)
            elif (value, slope) != expected:
                raise ArithmeticError((name, "recomputed objective or gradient changed"))
    result = dict(
        segments=plan.n,
        axis="xyz"[axis],
        reflected_fraction=center,
        slope=slope,
        central_difference=estimate,
    )
    for replay in rows:
        result["checkpoint" if replay else "ordinary"] = dict(
            median_ms=dict(
                zip(
                    ("prepare", "assemble", "solve", "project", "backward", "total"),
                    map(median, zip(*rows[replay], strict=True)),
                    strict=True,
                )
            ),
            saved_bytes=_retained(plan, axis, replay),
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    torch.set_num_threads(1)
    records = {name: measure(name, axis, args.repeats) for name, axis in CASES}
    print(json.dumps(dict(torch=torch.__version__, repeats=args.repeats, cases=records), indent=2))


if __name__ == "__main__":
    main()
