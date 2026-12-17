"""Optional Linux process-start benchmark. All workers use the same half.nec."""

import argparse
import csv
import json
import os
import resource
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

MODES = ("pynec", "numpy", "direct", "tensor", "operator")


def worker(mode):
    from ..reference.deck import parse
    from ..reference.models import MODELS

    if mode == "pynec":
        import PyNEC

        from ..reference.engine import run
    else:
        from .wire import Plan

        if mode == "operator":
            from .torch_op import cpu_plan
        if mode == "direct":
            import numpy as np

            from .native import assemble

    def once():
        m = parse((MODELS / "half.nec").read_text(), "free")
        if mode == "pynec":
            data, _ = run(PyNEC, m, False)
            return complex(data["impedance"][0])
        if mode == "operator":
            p = cpu_plan(m)
        else:
            p = Plan(m, "cpu" if mode == "tensor" else None)
        g = p.geometry()
        if mode == "direct":
            b = p.basis(g)
            z = assemble(p, g, b, "legacy", 1)
            x = np.linalg.solve(z, p.rhs(g))
            a, _, c = p.currents(g, b, x)
        else:
            a, _, c = p.solve(g, order="legacy")[3]
        return complex(1 / (a + c)[p.feeds[0]])

    z = once()
    first = perf_counter()
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    times = []
    for _ in range(20):
        start = perf_counter()
        value = once()
        times.append(perf_counter() - start)
        if abs(value - z) > 1e-9:
            raise ArithmeticError("Unstable port result")
    print(
        json.dumps(dict(first=first, peak_kib=peak, resident_s=median(times), R=z.real, X=z.imag))
    )


def bench():
    # Linux monotonic clock has a common epoch across the child processes.
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED="0",
    )
    for trial in range(len(MODES)):
        for mode in MODES[trial:] + MODES[:trial]:
            command = [sys.executable, "-m", "experiments.tensor.startup", "--worker", mode]
            begin = perf_counter()
            row = json.loads(subprocess.check_output(command, env=env, text=True))
            first = row.pop("first") - begin
            if first <= 0 or abs(complex(row["R"], row["X"]) - (84.82037 + 48.02248j)) > 1e-4:
                raise ArithmeticError("Bad worker result")
            yield dict(trial=trial, mode=mode, first_s=first, **row)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker", choices=MODES)
    options = p.parse_args()
    if options.worker:
        worker(options.worker)
    else:
        path = Path("research/startup.csv")
        table = list(bench())
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, table[0].keys())
            w.writeheader()
            w.writerows(table)
        for name in MODES:
            print(
                name,
                *(
                    median(r[k] for r in table if r["mode"] == name)
                    for k in ("first_s", "resident_s", "peak_kib")
                ),
            )
