"""Bounded dense GMRES and compressibility tests. No fast matrix-vector claim."""

import csv
from time import perf_counter

import numpy as np
from scipy.linalg import lu_factor, lu_solve, svdvals
from scipy.sparse.linalg import LinearOperator, gmres

from ..reference.engine import center_currents, normrel
from ..reference.models import RESULTS, ROOT


def factors(a, block):
    if block == 0:
        return None
    intervals = [slice(i, i + block) for i in range(0, len(a), block)]
    lu = [lu_factor(a[i, i], check_finite=False) for i in intervals]

    def apply(x):
        return np.concatenate(
            [lu_solve(f, x[s], check_finite=False) for f, s in zip(lu, intervals)]
        )

    return LinearOperator(a.shape, matvec=apply, dtype=a.dtype)


def study(name):
    with np.load(ROOT / ".build/snapshots" / (name + ".npz")) as f:
        arrays = dict(f)
    z, b = arrays["matrix"], arrays["rhs"]
    t = perf_counter()
    direct = lu_solve(lu_factor(z), b)
    direct_time = perf_counter() - t
    for k in (0, 41, 205):
        start = perf_counter()
        preconditioner = factors(z, k)
        ready = perf_counter()
        history = []
        y, info = gmres(
            z,
            b,
            M=preconditioner,
            rtol=1e-8,
            atol=0,
            restart=50,
            maxiter=10,
            callback=history.append,
            callback_type="pr_norm",
        )
        stop = perf_counter()
        current = center_currents(arrays | {"coeff": y})
        yield dict(
            name=name,
            block=k,
            iterations=len(history),
            info=info,
            actual_residual=normrel(z @ y, b),
            coefficient_rel=normrel(y, direct),
            current_rel=normrel(current, arrays["currents"]),
            setup_s=ready - start,
            iteration_s=stop - ready,
            full_lu_s=direct_time,
        )


def ranks(name):
    with np.load(ROOT / ".build/snapshots" / (name + ".npz")) as f:
        z = f["matrix"]
    # First four passive rods vs disjoint clusters of four successive rods.
    for i in [4, 5, 8, 12, 16, 21]:
        singular = svdvals(z[:164, i * 41 : (i + 4) * 41])
        for threshold in [1e-3, 1e-6, 1e-9]:
            k = int((singular > threshold * singular[0]).sum())
            yield dict(
                name=name,
                closest_m=(i - 3) / 24,
                threshold=threshold,
                dimension=164,
                rank=k,
                storage_fraction=2 * k / 164,
                frobenius_error=np.linalg.norm(singular[k:]) / np.linalg.norm(singular),
            )


if __name__ == "__main__":
    for filename, fn in [("gmres", study), ("rank", ranks)]:
        with open(RESULTS / (filename + ".csv"), "w") as out:
            w = None
            for model in ["reflector_free", "reflector_soil"]:
                for row in fn(model):
                    if not w:
                        w = csv.DictWriter(out, row.keys())
                        w.writeheader()
                    w.writerow(row)
