"""Repeated port drives and loads. Compare full coefficient vectors, not just feeds."""

import csv
import time
from dataclasses import replace

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from ..reference.engine import normrel, run
from ..reference.models import RESULTS, corpus
from ..tensor.wire import Plan


def rank_one(factors, b, i, v, loads):
    """Solve (Z + load e_i v^T) x = b. No conjugation of v."""
    pair = np.column_stack([b, np.eye(1, len(b), i, dtype=complex).ravel()])
    base, response = lu_solve(factors, pair, check_finite=False).T
    correction = loads * (v @ response)
    denominator = 1 + correction
    unsafe = abs(denominator) < 1.0e-9 * (1 + abs(correction))
    if unsafe.any():
        raise ArithmeticError("Reassemble suspect near-pole updates")
    return base[:, None] - response[:, None] * (loads * (v @ base) / denominator)


def selector(case, i):
    """A series load on segment i modifies a single row in the NEC basis."""
    v = np.zeros(len(case["rhs"]), dtype=complex)
    t = case["basis"]
    for _, j, a, b, c in t[t[:, 0] == i + 1]:
        v[int(j) - 1] -= (a + c) / case["geometry"][3, i]
    return v


def benchmark():
    import PyNEC

    m = dict(corpus())["yagi"]
    with np.load(RESULTS / "yagi.npz") as saved:
        case = dict(saved)
    z = case["matrix"]
    v = case["rhs"]
    n = m.n
    idx = 52  # middle segment of the passive director
    row = selector(case, idx)
    p = Plan(m)
    g = p.geometry()
    basis = p.basis(g)
    load = replace(m, loads=((0, 3, 11, 11, 50, 0, 0),))
    np.testing.assert_allclose(
        p.assemble(g, basis, "legacy") + 50 * np.eye(n)[:, idx, None] * row,
        Plan(load).assemble(g, basis, "legacy"),
        rtol=1e-11,
        atol=1e-10,
    )
    for kind in ("series_resistance", "voltage"):
        count = 1000 if kind == "series_resistance" else 100
        resistors = np.linspace(0.0, 200.0, count)
        indices = np.arange(count) % n
        rhs = (
            np.eye(n, dtype=complex)[:, indices]
            * (-1 / (case["geometry"][3] * case["wavelength"]))[indices]
        )

        def full():
            if kind == "voltage":
                return np.column_stack([lu_solve(lu_factor(z), b) for b in rhs.T])

            def one(r):
                a = z.copy()
                a[idx] += r * row
                return lu_solve(lu_factor(a), v)

            return np.column_stack([one(r) for r in resistors])

        def direct():
            if kind == "voltage":
                return lu_solve(lu_factor(z), rhs)
            return rank_one(lu_factor(z), v, idx, row, resistors)

        def reference():
            out = []
            for i in range(count):
                if kind == "voltage":
                    tag, j = divmod(int(indices[i]), 21)
                    model = replace(m, sources=((tag + 1, j + 1, 1.0),))
                else:
                    model = replace(m, loads=((0, 3, 11, 11, resistors[i], 0, 0),))
                out.append(run(PyNEC, model, False)[0]["currents"])
            return np.column_stack(out)

        def timed(fn, reps):
            times = []
            for _ in range(reps):
                t = time.perf_counter()
                value = fn()
                times.append(time.perf_counter() - t)
            return value, np.median(times)

        expected, t1 = timed(full, 5)
        candidate, t2 = timed(direct, 5)
        actual, t3 = timed(reference, 3)
        a, _, c = p.currents(g, basis, candidate.T)
        amps = (a + c).T
        by_column = np.linalg.norm(amps - actual, axis=0) / np.linalg.norm(actual, axis=0)
        assert by_column.max() < 1.0e-8
        yield dict(
            kind=kind,
            n=n,
            count=count,
            full_lu_s=t1,
            reuse_s=t2,
            pynec_full_s=t3,
            algebra_speedup=t1 / t2,
            coeff_rel=normrel(candidate, expected),
            max_current_rel=by_column.max(),
        )
    # Check a singular update is rejected, not reported as a very large current.
    factors = lu_factor(z)
    pole = -1 / (row @ lu_solve(factors, np.eye(n)[:, idx]))
    try:
        rank_one(factors, v, idx, row, np.array([pole]))
    except ArithmeticError:
        pass
    else:
        raise AssertionError("pole check missed")


if __name__ == "__main__":
    rows = list(benchmark())
    with open(RESULTS / "updates.csv", "w") as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
