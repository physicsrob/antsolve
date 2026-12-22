"""Compare the two public solver entry points in isolated single-threaded processes."""

import csv
import math
from statistics import median
import subprocess
import sys
from time import perf_counter

CASES = ("dipole", "doublet", "array", "derivatives")
METHODS = ("default", "nec2")
MODULE = "experiments.solvers.default.cost"


def calculation(case, method):
    import torch

    from examples import dipole_sweep, routed_doublet, yagi_rejection as yagi
    from antsolve import DefaultSolver, NEC2
    from antsolve.design import mesh_for

    torch.set_num_threads(1)
    solver = {"nec2": NEC2, "default": DefaultSolver}[method]()
    if case == "dipole":

        def run():
            return solver.simulate(dipole_sweep.DECK).results[1].impedances[0].real

        return run
    if case == "doublet":
        wires, feed, soil = routed_doublet.layout()
        mesh = mesh_for(wires, feed, max_length_m=1.0)

        def run():
            antenna = solver.solve(wires, feed, mesh=mesh, frequency_hz=7.1e6, ground=soil)
            return antenna.gain(azimuth_deg=90, elevation_deg=30).item()

        return run
    cuts = yagi.mesh(19)

    def run():
        u = torch.zeros(26, dtype=torch.float64, requires_grad=case == "derivatives")
        loss = yagi.objective(u, cuts, solver=solver)[0]
        if u.requires_grad:
            (gradient,) = torch.autograd.grad(loss, u)
            return gradient.norm().item()
        return loss.item()

    return run


def measure(case, method):
    import resource

    run = calculation(case, method)
    reference = run()
    times = []
    for _ in range(5):
        start = perf_counter()
        result = run()
        times.append(1000 * (perf_counter() - start))
        if not math.isfinite(result) or result != reference:
            raise ValueError("a warmed result changed")
    # Linux reports whole-process peak resident set size in KiB.
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return [case, method, *[round(t, 3) for t in times], round(median(times), 3), peak, reference]


def main():
    if sys.platform != "linux":
        raise SystemExit("the memory measurement requires Linux")
    if len(sys.argv) == 3:
        csv.writer(sys.stdout, lineterminator="\n").writerow(measure(*sys.argv[1:]))
        return
    if len(sys.argv) != 1:
        raise SystemExit(f"usage: python -m {MODULE}")
    print("case,solver,t1_ms,t2_ms,t3_ms,t4_ms,t5_ms,median_ms,peak_kib,control", flush=True)
    for i, case in enumerate(CASES):
        for method in (METHODS if i % 2 == 0 else reversed(METHODS)):
            subprocess.run([sys.executable, "-m", MODULE, case, method], check=True)


if __name__ == "__main__":
    main()
