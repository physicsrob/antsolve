"""Optional torch.compile CPU experiment. Compilation cost is reported separately."""

import csv
import time
from statistics import median

import torch

from ..linear_algebra.scale import rods
from ..reference.engine import normrel
from ..reference.models import RESULTS
from .wire import Geometry, Plan


def measure(n):
    p = Plan(rods(n), "cpu")
    g = p.geometry()

    def f(*args):
        geo = Geometry(*args)
        return p.assemble(geo, p.basis(geo), order=6)

    args = (g.center, g.direction, g.length, g.radius, g.wavelength)

    def benchmark(fn):
        def once():
            t = time.perf_counter()
            matrix = fn(*args)
            return matrix, time.perf_counter() - t

        value, cold = once()
        times = [once()[1] for _ in range(9)]
        return value.numpy(), cold, median(times)

    # Materialize the quadrature nodes before capture.
    a, _, eager = benchmark(f)
    t = time.perf_counter()
    compiled = torch.compile(f, fullgraph=True, dynamic=False)
    setup = time.perf_counter() - t
    b, cold, warm = benchmark(compiled)
    return dict(
        n=n,
        prepare_s=setup,
        first_call_s=cold,
        eager_s=eager,
        warm_s=warm,
        matrix_rel=normrel(a, b),
    )


if __name__ == "__main__":
    torch.set_num_threads(1)
    with open(RESULTS / "compile.csv", "w") as f:
        for i, n in enumerate([64, 256, 512]):
            row = measure(n)
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            f.flush()
            print(row, flush=True)
