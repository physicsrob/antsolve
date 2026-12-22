"""Measure the work behind the public examples without allocating a large matrix."""

import json
import tracemalloc
from unittest.mock import patch
import warnings

import torch

import antsolve
from antsolve.kernels.extension import Dense
from antsolve.solvers import ends
from antsolve.solvers.problem import Sampling, Wires

from .check import pair_cases


def _measure_matrix(text):
    """Observe a single solve without changing its inputs or output."""
    stats = {}
    original = Dense.solve

    def observe(system, rhs):
        (call,) = factory.call_args_list
        (matrix,) = call.args
        x = original(system, rhs)
        residual = (matrix @ x - rhs).norm()
        stats.update(
            unknowns=len(matrix),
            condition_2=torch.linalg.cond(matrix).item(),
            residual_over_rhs=(residual / rhs.norm()).item(),
            scaled_residual=(residual / (matrix.norm() * x.norm() + rhs.norm())).item(),
        )
        return x

    with (
        patch.object(Dense, "factor", wraps=Dense.factor) as factory,
        patch.object(Dense, "solve", observe),
    ):
        antsolve.simulate(text)
    if not stats:
        raise RuntimeError("the solver no longer uses this factorization path")
    return stats


def matrices():
    rows = {}
    for name, text in pair_cases():
        if name in ("single", "crossing", "different_cuts"):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", antsolve.AccuracyWarning)
                try:
                    rows[name] = _measure_matrix(text)
                except antsolve.DeckError as exc:
                    rows[name] = dict(rejection=str(exc))
    return rows


def zigzag(count):
    def point(i):
        return f"{i*.02:.2f} {(i%2)*.02:.2f} 1"

    wires = "\n".join(f"GW {i+1} 1 {point(i)} {point(i+1)} .001" for i in range(count))
    data = f"CE\n{wires}\nGE\nFR 0 1 0 0 300\nGN 0 0 0 0 13 .005\nEX 0 1 1 0 1\nXQ\nEN\n"
    (event,) = antsolve.parse_program(data).executions
    model = event.model
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    cells = ends.graded(Wires.from_model(model), sampling, model.ge == 1, model.patch_connections)
    n = sum(cells.parts)
    return dict(requested=model.n, internal=n, one_dense_block_bytes=16 * (3 * n) ** 2)


def sweep():
    deck = "CE\nGW 1 11 -.25 0 0 .25 0 0 .001\nGE\nFR 0 101 0 0 250 .5\nEX 1 1 361 0 90 0 0 0 1\nXQ\nEN\n"
    tracemalloc.start()
    try:
        program = antsolve.parse_program(deck)
        held, _ = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return dict(
        input_bytes=len(deck.encode("ascii")), actions=len(program.executions), python_bytes=held
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(matrices=matrices(), cuts=zigzag(512), sweep=sweep()), indent=2, allow_nan=False
        )
    )
