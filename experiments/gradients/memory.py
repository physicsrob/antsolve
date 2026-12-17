"""Compare allocations and gradients in fresh CPU processes.
Count distinct tensor storages that autograd asks to retain in the forward pass.
Peak RSS also includes imports, runtime caches, allocator behavior, and backward.
"""

import csv
import json
import resource
import subprocess
import sys
import time

from ..reference.models import RESULTS, dipole


def measure(n, mode):
    import torch
    from torch.utils.checkpoint import checkpoint

    from ..tensor.wire import Plan
    from .study import axial_geometry, var

    torch.set_num_threads(1)
    p = Plan(dipole(n, radius=0.0003), device="cpu", uniform=mode == "offset")
    L = var(0.49)

    def fill(length, rows):
        g = axial_geometry(p, length, 0.001)
        return p.block(g, p.basis(g), rows, 6)

    # Warm the checkpoint machinery and linear algebra before sampling RSS.
    checkpoint(lambda v: v**2, L, use_reentrant=False)
    torch.linalg.solve(torch.eye(3, dtype=torch.complex128), torch.ones(3, dtype=torch.complex128))
    saved = {}

    def pack(a):
        storage = a.untyped_storage()
        saved[storage.data_ptr()] = storage.nbytes()
        return a.detach()

    initial = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t = time.perf_counter()
    with torch.autograd.graph.saved_tensors_hooks(pack, lambda a: a):
        g = axial_geometry(p, L, 0.001)
        basis = p.basis(g)
        if mode == "checkpoint":
            z = torch.cat(
                [
                    checkpoint(fill, L, slice(j, j + 32), use_reentrant=False)
                    for j in range(0, n, 32)
                ],
                0,
            )
        else:
            z = p.assemble(g, basis, 6, tile=32 if mode == "tile" else None)
        x = torch.linalg.solve(z, p.rhs(g))
        a, _, c = p.currents(g, basis, x)
        r = (1 / (a + c)[p.feeds[0]]).real
    t1 = time.perf_counter()
    r.backward()
    t2 = time.perf_counter()
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(
        n=n,
        mode=mode,
        initial_kib=initial,
        peak_kib=peak,
        saved_bytes=sum(saved.values()),
        matrix_bytes=16 * n * n,
        forward_s=t1 - t,
        backward_s=t2 - t1,
        R=float(r.detach()),
        gradient=float(L.grad),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(measure(int(sys.argv[1]), sys.argv[2])))
    else:
        with open(RESULTS / "memory.csv", "w") as out:
            w = None
            for n in [51, 255, 511]:
                for mode in ["full", "tile", "checkpoint", "offset"]:
                    row = json.loads(
                        subprocess.check_output([sys.executable, "-m", __spec__.name, str(n), mode])
                    )
                    if not w:
                        w = csv.DictWriter(out, row.keys())
                        w.writeheader()
                    w.writerow(row)
                    out.flush()
                    print(n, mode, row["saved_bytes"], row["gradient"], flush=True)
