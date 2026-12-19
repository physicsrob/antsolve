"""Measure CPU time and peak RSS with a fresh process per setting.

The installed three-frequency Yagi gradient may need over 12 GiB of RAM.
Include 'yagi' explicitly to measure it.
"""

from argparse import ArgumentParser, SUPPRESS
import json
import os
import platform
import subprocess
import sys
from time import perf_counter_ns, process_time_ns

ORDERS = (128, 192, 256, 512)


def measure(case, method, mode, repeat):
    import resource
    from functools import partial

    import torch

    from examples import yagi_rejection as yagi
    from necneo import Galerkin
    from necneo.solvers import sinusoidal
    from .models import DOUBLETS, offset_pair, tilted_pair
    from .pairs import integrate
    from .study import Study, hybrid

    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    solver = {
        "installed": Galerkin(),
        "hybrid": Study(),
        "graded": Study(partial(hybrid, rule=partial(integrate, endpoints=False))),
        **{f"order-{n}": Study(partial(sinusoidal.galerkin_map, order=n)) for n in ORDERS},
    }[method]
    if case == "yagi":
        start = torch.zeros(26, dtype=torch.float64)
        mesh = yagi.mesh(19)
        segments = mesh.segment_count

        def objective(x):
            return yagi.objective(x, mesh, solver=solver)[0]

    elif case in ("offset", "tilted"):
        impedance, start_value = (offset_pair, 700.0) if case == "offset" else (tilted_pair, 0.5)
        start = torch.tensor(start_value, dtype=torch.float64)
        segments = 14

        def objective(x):
            return impedance(solver, x).imag

    else:
        model = DOUBLETS[case]
        start = model.start()
        segments = model.mesh().segment_count

        def objective(x):
            return model.impedance(solver, x).imag

    def step():
        x = start.clone().requires_grad_(mode == "gradient")
        result = objective(x)
        grad = torch.autograd.grad(result, x)[0].reshape(-1).tolist() if x.requires_grad else []
        return result.item(), grad

    # Warm the numerical path. Include the warm-up in peak process memory.
    expected = step()
    cpu, wall = [], []
    for _ in range(repeat):
        t0, c0 = perf_counter_ns(), process_time_ns()
        actual = step()
        cpu.append((process_time_ns() - c0) / 1e6)
        wall.append((perf_counter_ns() - t0) / 1e6)
        if actual != expected:
            raise ArithmeticError("value or gradient changed on repeat")
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(
        case=case,
        method=method,
        mode=mode,
        segments=segments,
        value=expected[0],
        gradient=expected[1],
        cpu_ms=cpu,
        wall_ms=wall,
        peak_mib=peak / (1024**2 if sys.platform == "darwin" else 1024),
        torch=torch.__version__,
        threads=torch.get_num_threads(),
        machine=platform.machine(),
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "cases",
        nargs="+",
        choices=[
            "offset",
            "tilted",
            "aligned",
            "staggered",
            "tight",
            "routed",
            "routed-staggered",
            "yagi",
        ],
    )
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--worker", nargs=2, help=SUPPRESS)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("repeat must be positive")
    if args.worker:
        print(json.dumps(measure(args.cases[0], *args.worker, args.repeat), allow_nan=False))
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for case in args.cases:
        methods = ["installed", "graded", "hybrid"]
        if case == "offset":
            methods.extend(f"order-{n}" for n in ORDERS)
        for mode in ("forward", "gradient"):
            for method in methods:
                cmd = [
                    sys.executable,
                    "-m",
                    __spec__.name,
                    case,
                    "--repeat",
                    str(args.repeat),
                    "--worker",
                    method,
                    mode,
                ]
                line = subprocess.check_output(cmd, text=True, env=env)
                print(line, end="", flush=True)


if __name__ == "__main__":
    main()
