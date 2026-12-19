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


def measure(case, method, mode, repeat, *, inputs=None):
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
    defaults = {
        "installed": Galerkin(),
        "hybrid": Study(),
        "graded": Study(partial(hybrid, rule=partial(integrate, endpoints=False))),
        **{f"order-{n}": Study(partial(sinusoidal.galerkin_map, order=n)) for n in ORDERS},
    }
    if case != "angled":
        if method in defaults:
            solver = defaults[method]
        else:
            from .line_systems import solver as line_solver

            solver = line_solver(method)
    if case == "angled":
        from .line_checks import rule
        from .validate import _batch, moved

        # Actual interactions, before junction assembly. The twelve shared
        # perturbations exercise every group of geometrical derivatives.
        if inputs is None:
            from .line_systems import pair_inputs

            inputs = pair_inputs()
        pairs = _batch(list(inputs.values()))
        name = method.removesuffix("-auto")
        block = rule(name, analytic=name == method)
        start = torch.zeros(12, dtype=torch.float64)

        def objective(x):
            values = block(*moved(pairs, x))
            return values.real.sum() + 0.5 * values.imag.sum()

    elif case in ("test299", "helix"):
        from .line_systems import scaled_wire

        segments, measured, deck = scaled_wire(case, solver)
        start = torch.ones(2, dtype=torch.float64)
        expected = solver.simulate(deck.data, dialect=deck.dialect).results[0].impedances[0]
        if abs(measured(start).item() - expected) > 1e-6:
            raise ArithmeticError(f"{case} differs from the original deck")

        def objective(x):
            return measured(x).imag

    elif case == "yagi":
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
        **({"pairs": len(pairs[0])} if case == "angled" else {"segments": segments}),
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
            "helix",
            "test299",
            "angled",
        ],
    )
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument(
        "--lines",
        action="store_true",
        help="compare nearby integral variants with the original hybrid",
    )
    parser.add_argument("--worker", nargs=2, help=SUPPRESS)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("repeat must be positive")
    if args.worker:
        inputs = json.load(sys.stdin) if args.cases[0] == "angled" else None
        result = measure(args.cases[0], *args.worker, args.repeat, inputs=inputs)
        print(json.dumps(result, allow_nan=False))
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for case in args.cases:
        inputs = None
        methods = ["installed", "graded", "hybrid"]
        if case == "angled":
            # Extract these once in a separate process. Loading the corpus
            # in each worker would include entire deck solves in peak RSS.
            capture = [
                sys.executable,
                "-m",
                "experiments.integration.line_systems",
                "--pair-inputs",
            ]
            inputs = subprocess.check_output(capture, text=True, env=env)
            methods = [
                "hybrid",
                "weak-auto",
                "regular-auto",
                "edges-auto",
                "weak",
                "regular",
                "edges",
                "edges-12",
            ]
        elif args.lines:
            methods = ["hybrid", "weak", "regular", "edges", "edges-12"]
        elif case == "offset":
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
                line = subprocess.check_output(cmd, input=inputs, text=True, env=env)
                print(line, end="", flush=True)


if __name__ == "__main__":
    main()
