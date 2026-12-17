"""Time a complete spacing study, starting each run without any solved block."""

import csv
from time import perf_counter

from ..reference.engine import normrel
from ..reference.models import RESULTS, reflector
from ..reference.probe import Probe
from .reflector import Reuse, compare

SPACINGS = (0.2, 0.1, 0.15, 0.25, 0.3)
METHODS = ("reference", "lapack", "retained")
CASES = ((7, 11, -1, True), (25, 41, 2, False), (25, 41, 2, True))


def sweep(probe, case, method, points):
    """Include constructing models, cache keys, the initial solve and extraction."""
    rods, n, ground, pattern = case
    start = perf_counter()
    worker = Reuse(probe)
    results = []
    for k, h in enumerate(points):
        model = reflector(rods, n, h, ground)
        call = ("reuse" if k else "initialize") if method == "retained" else method
        answer, _ = worker.simulate(model, call, pattern)
        results.append(answer)
        if not k:
            first = perf_counter()
    finished = perf_counter()
    return results, dict(first_s=first - start, total_s=finished - start)


def check(baseline, results):
    errors = {}
    for ref, actual in zip(baseline, results, strict=True):
        values = compare(ref, actual)
        values["power_rel"] = normrel(actual["input_power"], ref["input_power"])
        for key, value in values.items():
            if not 0 <= value < 1e-6:
                raise AssertionError(f"{key} error {value} in complete sweep")
            errors[key] = max(float(value), errors.get(key, 0.0))
    return {
        k: errors.get(k, "")
        for k in (
            "impedance_rel",
            "power_rel",
            "currents_rel",
            "etheta_rel",
            "ephi_rel",
            "gain_error_db",
        )
    }


def study():
    probe = Probe()
    for case in CASES:
        rods, n, ground, pattern = case
        # Each method appears in each run-order position exactly once.
        # Match each sequence of edits between the three paths.
        for trial in range(len(METHODS)):
            points = SPACINGS[trial:] + SPACINGS[:trial]
            methods = METHODS[trial:] + METHODS[:trial]
            outputs = {}
            timing = {}
            for method in methods:
                outputs[method], timing[method] = sweep(probe, case, method, points)
            for index, method in enumerate(methods):
                yield dict(
                    env=rods * n,
                    n=n,
                    ground=ground,
                    pattern=pattern,
                    trial=trial,
                    order=index,
                    method=method,
                    spacings_m=" ".join(map(str, points)),
                    **timing[method],
                    **check(outputs["reference"], outputs[method]),
                )


if __name__ == "__main__":
    with (RESULTS / "whole_sweep.csv").open("w", newline="") as f:
        for i, row in enumerate(study()):
            if not i:
                writer = csv.DictWriter(f, fieldnames=row.keys())
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(
                row["env"],
                row["pattern"],
                row["trial"],
                row["method"],
                f"{row['total_s']:.4f}",
                flush=True,
            )
