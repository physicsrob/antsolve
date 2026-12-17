"""FP32 factorization with FP64 residuals, measured on CPU using real NEC matrices."""

import csv
from time import perf_counter

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.linalg.lapack import zgecon

from ..reference.engine import center_currents, normrel
from ..reference.models import RESULTS, ROOT, corpus


def evaluate(m, ref):
    z, b, x = ref["matrix"], ref["rhs"], ref["coeff"]
    size = len(b)
    norm = np.linalg.norm(z, ord=1)
    norm_inf = np.linalg.norm(z, ord=np.inf)
    ff = lu_factor(z, check_finite=False)
    rcond, info = zgecon(ff[0], norm)
    if info != 0:
        raise ArithmeticError("condition estimate failed")

    def trial(mixed):
        start = perf_counter()
        a = z.astype(np.complex64) if mixed else z
        factors = lu_factor(a, check_finite=False)

        def solve(rhs):
            return lu_solve(factors, rhs.astype(a.dtype, copy=False), check_finite=False).astype(
                np.complex128, copy=False
            )

        y = solve(b)
        t = [perf_counter() - start]
        solutions = [y]
        if mixed:
            for _ in range(3):
                y = y + solve(b - z @ y)
                t.append(perf_counter() - start)
                solutions.append(y)
        return t, solutions

    repeats = 5 if size < 200 else 3
    times = [trial(False)[0][0] for _ in range(repeats)]
    mixed = [trial(True) for _ in range(repeats)]
    mixed_t = np.median([t for t, _ in mixed], axis=0)
    rows = []
    feeds = []
    tags = np.repeat([w.tag for w in m.wires], [w.n for w in m.wires])
    for tag, i, v in m.sources:
        feeds.append((np.flatnonzero(tags == tag)[i - 1], v))
    for iteration, y in enumerate(mixed[-1][1]):
        cur = center_currents(ref | {"coeff": y})
        port = np.array([v / cur[i] for i, v in feeds])
        backward = np.linalg.norm(z @ y - b, np.inf) / (
            norm_inf * np.linalg.norm(y, np.inf) + np.linalg.norm(b, np.inf)
        )
        rows.append(
            dict(
                n=size,
                condition_estimate=1 / rcond,
                corrections=iteration,
                backward_error=backward,
                coeff_rel=normrel(y, x),
                current_rel=normrel(cur, ref["currents"]),
                port_rel=normrel(port, ref["impedance"]),
                seconds_fp64=np.median(times),
                seconds_mixed=mixed_t[iteration],
            )
        )
    return rows


def run():
    for name, m in corpus():
        folder = RESULTS if m.n < 200 else ROOT / ".build/snapshots"
        with np.load(folder / (name + ".npz")) as f:
            arrays = dict(f)
        for row in evaluate(m, arrays):
            yield dict(name=name, **row)


if __name__ == "__main__":
    with open(RESULTS / "precision.csv", "w") as f:
        for i, row in enumerate(run()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
