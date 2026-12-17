"""Whole-study timings: 201 distinct frequencies and 1000 dipole shapes."""

import csv
import statistics
import time
from dataclasses import replace

import numpy as np

from ..reference.engine import normrel, run
from ..reference.models import RESULTS, dipole
from .wire import Plan


def program(device, model, kind, values, uniform, batch, order):
    p = Plan(model, device, uniform=uniform)
    value = p.alg.arr(values)

    def work():
        output = []
        for i in range(0, len(values), batch):
            q = value[i : i + batch]
            if kind == "frequency":
                g = p.geometry(frequency=q)
            else:
                stretch = q[:, None, None] / 0.5
                g = p.geometry(starts=p.starts * stretch, ends=p.ends * stretch)
            _, _, _, (a, _, c) = p.solve(g, order=order)
            output.append(1 / (a + c)[..., p.feeds[0]])
        z = p.alg.xp.concatenate(output, 0)
        return z.cpu().numpy() if device else z

    return work


def pynec_work(model, kind, values):
    import PyNEC

    def work():
        out = []
        for q in values:
            m = replace(model, f=q / 1e6) if kind == "frequency" else dipole(model.n, q)
            out.append(run(PyNEC, m, False)[0]["impedance"][0])
        return np.array(out)

    return work


def sweep(gpu=False):
    import torch

    torch.set_num_threads(1)
    m = dipole(51)
    for kind, values in [
        ("frequency", np.linspace(250e6, 350e6, 201)),
        ("geometry", np.linspace(0.4, 0.6, 1000)),
    ]:
        baseline = None
        for backend in ["pynec", "cuda"] if gpu else ["pynec", "numpy", "torch"]:
            device = {"cuda": "cuda", "numpy": None, "torch": "cpu"}.get(backend)
            configs = (
                [(False, 1, "legacy")]
                if backend == "pynec"
                else [
                    (False, 16, 6),
                    (True, 1, 6),
                    (True, 16, 6),
                    (True, 64, 6),
                    (True, 64, "legacy"),
                ]
            )
            for uniform, batch, order in configs:
                fn = (
                    pynec_work(m, kind, values)
                    if backend == "pynec"
                    else program(device, m, kind, values, uniform, batch, order)
                )
                trials = []
                for i in range(4):
                    start = time.perf_counter()
                    z = fn()
                    trials.append(time.perf_counter() - start)
                if baseline is None:
                    baseline = z.copy()
                seconds = statistics.median(trials[1:])
                print(kind, backend, uniform, batch, order, round(seconds, 4), flush=True)
                yield dict(
                    study=kind,
                    n=m.n,
                    count=len(z),
                    backend=backend,
                    offset_reuse=uniform,
                    batch=batch,
                    order=order,
                    cold_study_s=trials[0],
                    median_s=seconds,
                    solves_s=len(z) / seconds,
                    port_rel=normrel(z, baseline),
                    max_relative=abs((z - baseline) / baseline).max(),
                )


if __name__ == "__main__":
    import sys

    gpu = "--cuda" in sys.argv
    with open(RESULTS / ("batch_cuda.csv" if gpu else "batch.csv"), "w") as f:
        for i, row in enumerate(sweep(gpu)):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            f.flush()
