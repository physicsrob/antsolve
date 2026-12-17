"""End-to-end experiments. The only allowed changes are disconnected antenna edits."""

import csv
import ctypes as ct
import traceback
from dataclasses import replace
from math import dist, isfinite

import numpy as np

from experiments.incremental.schur import Environment, full_solve
from experiments.reference.engine import normrel, run
from experiments.reference.models import RESULTS, reflector
from experiments.reference.probe import Probe

callback = ct.CFUNCTYPE(ct.c_int, ct.c_long, ct.POINTER(ct.c_double), ct.POINTER(ct.c_double))


def invariant(model):
    if (
        len(model.wires) < 2
        or model.wires[-1].tag != 2
        or any(w.tag != 1 for w in model.wires[:-1])
    ):
        raise ValueError("Expected environment followed by one independent antenna")
    driver = model.wires[-1]

    # This bound is conservative. It also prevents the legacy connection
    # tolerance from snapping thin wires together despite disjoint radii.
    def join_tol(w):
        length = dist(w.a, w.b)
        if not (isfinite(length) and length > 0 and w.n > 0 and 0 < w.radius < float("inf")):
            raise ValueError("Degenerate wire")
        return 0.001 * length / w.n

    y_min = min(driver.a[1], driver.b[1])
    tolerance = join_tol(driver)
    for w in model.wires[:-1]:
        if (
            w.a[1] != 0
            or w.b[1] != 0
            or y_min <= max(w.radius + driver.radius, tolerance, join_tol(w))
        ):
            raise ValueError("Driver must remain separate from the stationary plane")
    if any(load[1] not in (1, 2) for load in model.loads):
        raise ValueError("Only explicitly tagged loads supported")
    return (
        model.wires[:-1],
        model.f,
        model.ground,
        model.soil,
        model.ek,
        tuple(x for x in model.loads if x[1] == 1),
    )


class Reuse:
    def __init__(self, p):
        self.p = p
        self.key = None
        self.p.lib.use_solver.argtypes = [callback, ct.c_long]
        self.p.lib.use_solver.restype = None

    def simulate(self, m, method, pattern=True, validate=None):
        if method not in ("reference", "lapack", "initialize", "reuse"):
            raise ValueError("Unknown solve method")
        key = invariant(m) if method in ("initialize", "reuse") else None
        ne = m.n - m.wires[-1].n
        if method == "reuse" and self.key != key:
            raise ValueError("Stale environment cache")

        @callback
        def solve(n, a, b):
            try:
                z = np.ctypeslib.as_array(a, shape=(2 * n * n,)).view(complex).reshape(n, n)
                v = np.ctypeslib.as_array(b, shape=(2 * n,)).view(complex)
                if validate is not None:
                    for block in [np.s_[ne:, :], np.s_[:ne, ne:]]:
                        np.testing.assert_array_equal(z[block], validate[block])
                if method == "lapack":
                    v[:] = full_solve(z, v)
                else:
                    if method == "initialize":
                        self.env = Environment.factor(z[:ne, :ne])
                        self.key = key
                    v[:] = self.env.solve(z[:ne, ne:], z[ne:, :ne], z[ne:, ne:], v)
                return 0
            except BaseException:
                traceback.print_exc()
                return 1

        self.p.start(False)
        lib = self.p.lib
        if method != "reference":
            lib.use_solver(solve, ne if method == "reuse" else 0)
        try:
            results, timing = run(self.p.api, m, pattern)
        finally:
            lib.use_solver(callback(), 0)
        return results, timing | self.p.profile()


def compare(ref, candidate):
    fields = [k for k in ("impedance", "currents", "etheta", "ephi") if k in ref]
    errors = {k + "_rel": normrel(candidate[k], ref[k]) for k in fields}
    if "gain" in ref:
        mask = ref["gain"] > ref["gain"].max() - 60
        errors["gain_error_db"] = abs(ref["gain"][mask] - candidate["gain"][mask]).max()
    return errors


def study(quick=False):
    p = Probe()
    runner = Reuse(p)
    for count, n, ground in [(7, 11, -1), (25, 41, -1), (25, 41, 2), (37, 41, 2)]:

        def model(h):
            return reflector(count, n, h, ground)

        env = n_env = model(0.2).n - n
        for h in [0.2, 0.1, 0.3]:
            m = model(h)
            print("checking", n_env, n, h, flush=True)
            p.start()
            ref, _ = run(p.api, m, False)
            snapshot = p.arrays()
            z = snapshot["matrix"]
            if h == 0.2:
                static = z[:env, :env].copy()
                runner.simulate(m, "initialize", False)
            np.testing.assert_array_equal(static, z[:env, :env])
            new, _ = runner.simulate(m, "reuse", False, validate=z)
            assert normrel(new["currents"], ref["currents"]) < 1e-8
            del z, snapshot
            if quick:
                return
        for bad in [
            replace(m, f=3.81),
            replace(m, ground=1),
            reflector(count + 1, n, 0.2, ground),
            replace(m, soil=(7.0, 0.001)),
            replace(m, loads=((5, 1, 0, 0, 5e7, 0, 0),)),
        ]:
            try:
                runner.simulate(bad, "reuse", False)
            except ValueError:
                pass
            else:
                raise AssertionError("Stale factors were accepted")
        for pattern in [False, True]:
            for rep, h in enumerate([0.2, 0.1, 0.15, 0.25, 0.3]):
                m = model(h)
                ref = None
                methods = ["reference", "lapack", "initialize", "reuse"]
                for method in methods if rep % 2 == 0 else [methods[0], *methods[:0:-1]]:
                    out, t = runner.simulate(m, method, pattern)
                    if ref is None:
                        ref = out
                    errors = compare(ref, out)
                    assert max(errors.values()) < 1e-6, errors
                    elapsed = t["prepare"] + t["execute"] + t["extract"]
                    print(
                        n, pattern, h, method, round(elapsed, 4), max(errors.values()), flush=True
                    )
                    yield dict(
                        env=env,
                        n=n,
                        pattern=pattern,
                        spacing_m=h,
                        ground=ground,
                        method=method,
                        seconds=elapsed,
                        assembly=t["assembly"],
                        ground_setup=t["ground"],
                        factor_and_solve=t["factor"] + t["backsolve"],
                        far_field=t["pattern"],
                        R=out["impedance"][0].real,
                        X=out["impedance"][0].imag,
                        **{
                            k: errors.get(k, "")
                            for k in [
                                "impedance_rel",
                                "currents_rel",
                                "etheta_rel",
                                "ephi_rel",
                                "gain_error_db",
                            ]
                        },
                    )


if __name__ == "__main__":
    import sys

    if "--check" in sys.argv:
        list(study(True))
    else:
        with open(RESULTS / "reuse.csv", "w") as f:
            for i, row in enumerate(study()):
                if not i:
                    writer = csv.DictWriter(f, row.keys())
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
