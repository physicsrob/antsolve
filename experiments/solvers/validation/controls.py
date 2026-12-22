"""Compare solved currents at the same physical drive in each checkout control."""

from concurrent.futures import ProcessPoolExecutor
import csv
from math import isfinite, pi
from multiprocessing import get_context
import sys

import torch

from experiments.galerkin import observe
from antsolve.kernels import Plan
from antsolve.solvers.problem import Sampling, Wires


@torch.no_grad()
def solve(solver, sample):
    model = sample.model
    plan = Plan(model)
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    system = solver.prepare(Wires.from_model(model), sampling, model.f * 1e6)
    sources = tuple(
        sampling.voltage_on_segment(i + 1, v) for i, v in enumerate(plan.voltage.tolist()) if v
    )
    solution = system.excite(sources)
    g, abc = system.geometry, solution._abc
    phi = pi / 2 if sample.case == "pair" else 0.0
    read = observe.metrics(plan, g, abc=abc, phi90=phi)

    # The model contains one distributed 1 V excitation. Combine its segments
    # with the same real voltage weights used for the work current.
    native = sum(s.peak_v * i for s, i in zip(sources, solution.port_currents_a, strict=True))
    prefix = "" if solver.name == "galerkin" else "center_"
    expected = complex(read[prefix + "r_ohm"], read[prefix + "x_ohm"])
    torch.testing.assert_close(1 / native, native.new_tensor(expected), rtol=1e-9, atol=1e-9)
    read.update(native_i_real_a=native.real.item(), native_i_imag_a=native.imag.item())
    return g, abc, read


def collect(measure, cases, jobs):
    """Keep the same output order for local and concurrent evaluations."""
    if jobs == 1:
        for case in cases:
            yield from measure(case)
        return
    if jobs < 1:
        raise ValueError("jobs must be positive")
    cases = tuple(cases)
    with ProcessPoolExecutor(min(jobs, len(cases)), mp_context=get_context("spawn")) as pool:
        for group in pool.map(measure, cases):
            yield from group


def write(rows):
    writer = None
    for row in rows:
        if any(not isfinite(v) for v in row.values() if not isinstance(v, str)):
            raise ArithmeticError(row)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: format(v, ".12g") if isinstance(v, float) else v for k, v in row.items()}
        )
        sys.stdout.flush()
