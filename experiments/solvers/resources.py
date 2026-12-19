"""Measure Galerkin objective and gradient costs in fresh CPU processes.

Run `python -m experiments.solvers.resources doublet` from the checkout.
Each mode uses the same starting dimensions, mesh, frequencies and objective
from the design study. Peak RSS includes imports, one warmup and two measured
steps. CPU seconds are the mean of those two steps. Each worker runs with one
numerical thread and checks that its results repeat exactly.

Reverse mode differentiates the scalar objective in one backward pass.
jacfwd obtains all derivatives and the value in one forward-mode call.
"""

import json
import os
import subprocess
import sys
from argparse import SUPPRESS, ArgumentParser
from dataclasses import replace
from time import process_time

import numpy as np
import torch

from experiments.design import problems

from . import Galerkin

MODES = ("reverse", "jacfwd")
CASES = {p.name: p for p in problems.PROBLEMS}


def _measure(case, mode):
    import resource

    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    case = replace(case, solve=Galerkin().solve)
    mesh = case.mesh()
    start = torch.tensor(case.start, dtype=torch.float64)

    def objective(x):
        return case.evaluate(x, mesh)[0]

    def with_value(x):
        value = objective(x)
        return value, value

    def step():
        if mode == "jacfwd":
            gradient, value = torch.func.jacfwd(with_value, has_aux=True)(start)
        else:
            x = start.clone().requires_grad_()
            value = objective(x)
            (gradient,) = torch.autograd.grad(value, x)
        return value.item(), gradient.tolist()

    reference = step()
    begin = process_time()
    for _ in range(2):
        if step() != reference:
            raise ArithmeticError("objective or gradient changed on a repeated step")
    seconds = (process_time() - begin) / 2
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(
        problem=case.name,
        mode=mode,
        segments=mesh.segment_count,
        cpu_threads=torch.get_num_threads(),
        peak_mib=peak / (1024**2 if sys.platform == "darwin" else 1024),
        cpu_seconds=seconds,
        value=reference[0],
        gradient=reference[1],
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("problem", choices=CASES, nargs="?", default="doublet")
    parser.add_argument("--worker", choices=MODES, help=SUPPRESS)
    args = parser.parse_args()
    if sys.platform not in ("linux", "darwin"):
        print("Skipping peak RSS measurement outside Linux and macOS.", file=sys.stderr)
        return
    if args.worker:
        print(json.dumps(_measure(CASES[args.problem], args.worker), allow_nan=False))
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    reference = None
    for mode in MODES:
        cmd = [sys.executable, "-m", __spec__.name, args.problem, "--worker", mode]
        line = subprocess.check_output(cmd, env=env, text=True)
        result = json.loads(line)
        values = [result["value"], *result["gradient"]]
        if reference is None:
            reference = values
        np.testing.assert_allclose(values, reference, rtol=1e-7, atol=1e-9)
        print(line, end="", flush=True)


if __name__ == "__main__":
    main()
