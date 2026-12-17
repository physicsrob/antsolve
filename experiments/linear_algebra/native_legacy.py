"""Does the speedup survive a like-for-like quadrature and observation request?"""

import csv
from statistics import median
from time import perf_counter

import numpy as np

from ..reference.engine import normrel, run
from ..reference.models import RESULTS, ROOT, corpus
from ..tensor.native import assemble
from ..tensor.wire import Plan
from .scale import rods


def parity():
    for name, m in corpus():
        if m.ek or m.ground != -1 or m.loads:
            continue
        p = Plan(m)
        g = p.geometry()
        basis = p.basis(g)
        matrix = assemble(p, g, basis, "legacy", 4)
        x = np.linalg.solve(matrix, p.rhs(g))
        a, _, c = p.currents(g, basis, x)
        folder = RESULTS if m.n < 200 else ROOT / ".build/snapshots"
        with np.load(folder / (name + ".npz")) as data:
            yield dict(
                name=name,
                n=m.n,
                matrix_rel=normrel(matrix, data["matrix"]),
                current_rel=normrel(a + c, data["currents"]),
            )


def timings():
    import PyNEC

    for n in [32, 128, 256, 512, 1024, 2048, 4096]:
        m = rods(n)

        def trial(t):
            begin = perf_counter()
            if not t:
                out, _ = run(PyNEC, m, False)
                return perf_counter() - begin, 0, 0, out["currents"]
            plan = Plan(m)
            g = plan.geometry()
            basis = plan.basis(g)
            t0 = perf_counter()
            z = assemble(plan, g, basis, "legacy", t)
            t1 = perf_counter()
            x = np.linalg.solve(z, plan.rhs(g))
            t2 = perf_counter()
            a, _, c = plan.currents(g, basis, x)
            currents = a + c
            return perf_counter() - begin, t1 - t0, t2 - t1, currents

        trials = 7 if n < 256 else 5 if n <= 512 else 3 if n <= 2048 else 2
        results = {k: [] for k in (0, 1, 4)}
        errors = {1: [], 4: []}
        for rep in range(trials):
            for k in (0, 1, 4) if rep % 2 == 0 else (4, 1, 0):
                results[k].append(trial(k))
            for k in (1, 4):
                errors[k].append(normrel(results[k][-1][-1], results[0][-1][-1]))
        for k in (1, 4):
            full = median(v[0] for v in results[0])
            total = median(v[0] for v in results[k])
            yield dict(
                n=n,
                threads=k,
                trials=trials,
                reference=full,
                total=total,
                ratio=full / total,
                fill=median(v[1] for v in results[k]),
                solve=median(v[2] for v in results[k]),
                current_rel=max(errors[k]),
            )


if __name__ == "__main__":
    for name, fn in [("native_parity", parity), ("native_legacy", timings)]:
        with open(RESULTS / (name + ".csv"), "w") as f:
            for i, row in enumerate(fn()):
                if not i:
                    writer = csv.DictWriter(f, row.keys())
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                print(row, flush=True)
