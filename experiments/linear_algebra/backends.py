"""CPU crossovers. One BLAS thread, one or four native fill workers."""

import csv
import statistics
import time

import numpy as np

from ..reference.engine import normrel
from ..reference.models import RESULTS
from ..tensor.native import assemble
from ..tensor.wire import Plan
from .scale import rods


def timing(f, trials=5, warmup=True):
    if warmup:
        f()
    samples = []
    for i in range(trials):
        t0 = time.perf_counter()
        value = f()
        samples.append(time.perf_counter() - t0)
    return value, statistics.median(samples), min(samples)


def measurements():
    import torch

    torch.set_num_threads(1)
    for n in [16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:
        m = rods(n)
        baseline = None
        for backend in ["native1", "native4", "numpy", "torch", "numpy-legacy", "torch-legacy"]:
            if n > 1024 and not backend.startswith("native"):
                continue
            is_torch = backend.startswith("torch")
            p = Plan(m, "cpu" if is_torch else None)

            def pre():
                g = p.geometry()
                return g, p.basis(g), p.rhs(g)

            (g, b, v), prep, _ = timing(pre)
            count = 7 if n <= 128 else 5 if n <= 512 else 3 if n <= 2048 else 2

            def fill():
                if backend.startswith("native"):
                    return assemble(p, g, b, threads=int(backend[-1]))
                return p.assemble(
                    g, b, "legacy" if "legacy" in backend else 6, 64 if n > 256 else None
                )

            a, build, best = timing(fill, count, n <= 512)

            def solve(matrix=a):
                return p.alg.xp.linalg.solve(matrix, v)

            x, solve_time, _ = timing(solve, count, n <= 1024)

            def recover():
                d, _, e = p.currents(g, b, x)
                return np.asarray(d + e)

            cur, post, _ = timing(recover)
            zin = 1 / cur[p.feeds[0]]
            if baseline is None:
                baseline = cur.copy()
            print(n, backend, round(build, 5), round(solve_time, 5), flush=True)
            yield dict(
                n=n,
                backend=backend,
                trials=count,
                prepare=prep,
                fill=build,
                fill_min=best,
                solve=solve_time,
                current_projection=post,
                total_components=prep + build + solve_time + post,
                current_rel_native=normrel(cur, baseline),
                R=zin.real,
                X=zin.imag,
            )
            del a


if __name__ == "__main__":
    with open(RESULTS / "backends.csv", "w") as f:
        for i, row in enumerate(measurements()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            f.flush()
