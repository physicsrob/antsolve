"""Time two optimizers on the same 26-variable Yagi problem. Requires SciPy.

Both start from Martin Steyer's 14-element 70 cm Yagi (DK7ZB).
https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

import argparse
import json
from pathlib import Path
import platform
import runpy
from statistics import median
import time

import numpy as np
import scipy
from scipy.optimize import minimize
import torch

from antsolve import DefaultSolver, NEC2

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/yagi_rejection.py"
DEMO = runpy.run_path(str(EXAMPLE))
TARGETS_DB = (23, 24, 25)
MIN_GAIN_DBI = 16
MAX_SWR = 1.5


class Finished(Exception):
    """Stop either optimizer at the first trial meeting all three requirements."""


def search(method, cuts, radius, limit, solver):
    trials = 0
    first = {}
    start = time.perf_counter()

    def observe(loss, rejection, forward, swr):
        nonlocal trials
        trials += 1
        db, gain, match = rejection.item(), forward.item(), swr.item()
        if gain >= MIN_GAIN_DBI and match <= MAX_SWR:
            for target in TARGETS_DB:
                if db >= target and target not in first:
                    first[target] = dict(
                        trial=trials,
                        seconds=round(time.perf_counter() - start, 4),
                        rejection_db=round(db, 5),
                        realized_dbi=round(gain, 5),
                        swr=round(match, 5),
                        loss=round(loss.item(), 5),
                    )
        if trials >= limit or TARGETS_DB[-1] in first:
            raise Finished

    def evaluate(u):
        trial = DEMO["objective"](torch.from_numpy(u), cuts, solver=solver)
        observe(*trial)
        return trial[0].item()

    try:
        if method == "L-BFGS":
            # The observer runs after backward(), including on the final trial.
            DEMO["optimize"](cuts, on_trial=observe, solver=solver)
        elif method == "COBYQA":
            minimize(
                evaluate,
                np.zeros(26),
                method=method,
                options=dict(initial_tr_radius=radius, maxfev=limit),
            )
        else:
            raise ValueError(method)
    except Finished:
        pass
    return dict(method=method, trials=trials, first=first)


def benchmark(repeats, radius, limit, solver):
    cuts = DEMO["mesh"](19)
    methods = ("L-BFGS", "COBYQA")
    for method in methods:
        search(method, cuts, radius, limit=3, solver=solver)  # Warm imports and numerical kernels.
    runs = []
    for i in range(repeats):
        for method in (methods if i % 2 == 0 else methods[::-1]):
            runs.append(search(method, cuts, radius, limit, solver))
    summary = {}
    for method in methods:
        hits = [
            r["first"][TARGETS_DB[-1]]
            for r in runs
            if r["method"] == method and TARGETS_DB[-1] in r["first"]
        ]
        summary[method] = dict(
            reached=len(hits),
            median_seconds=median(h["seconds"] for h in hits) if len(hits) == repeats else None,
            median_trials=median(h["trial"] for h in hits) if len(hits) == repeats else None,
        )
    return dict(
        solver=solver.name,
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        torch=torch.__version__,
        torch_threads=torch.get_num_threads(),
        segments=cuts.segment_count,
        target_mhz=DEMO["TARGET_MHZ"].tolist(),
        min_rejection_db=TARGETS_DB[-1],
        min_realized_dbi=MIN_GAIN_DBI,
        max_swr=MAX_SWR,
        max_trials=limit,
        cobyqa_initial_tr_radius=radius,
        repeats=repeats,
        summary=summary,
        runs=runs,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--radius", type=float, default=0.4)
    parser.add_argument("--limit", type=int, default=450)
    parser.add_argument("--compat", action="store_true", help="reproduce the NEC-2 study")
    args = parser.parse_args()
    if args.repeats < 1 or args.radius <= 0 or args.limit < 1:
        parser.error("use positive repeats, radius and trial limit")
    torch.set_num_threads(1)
    print(
        json.dumps(
            benchmark(args.repeats, args.radius, args.limit, NEC2() if args.compat else DefaultSolver()),
            indent=2,
        )
    )
