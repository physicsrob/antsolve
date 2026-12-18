"""Paired NEC2DX checks of the Yagi cut lists under cutting and drilling errors."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

import numpy as np

from examples.yagi_tolerances import REDESIGN

from .yagi_checks import ROOT, sweep

# Preserve the original 32 builds in yagi_checks.csv and the 96-build extension.
INITIAL = ((20261218, 32), (20261219, 96))
HELD_OUT = ((20261220, 256),)

# python examples/yagi_tolerances.py --optimize nominal
NOMINAL_ONLY = np.array(
    [338, 340, 316, 302, 289, 291, 290, 285, 289, 285, 273, 282, 284, 259]
    + [152, 193, 327, 581, 852, 1095, 1382, 1657, 1905, 2205, 2505, 2741]
)


def plans(initial):
    """Specify which coordinates get half the error of the common draw."""
    yield "redesign", "redesign", ()
    yield "reflector_driven", "redesign", (0, 1)
    yield "first_directors", "redesign", (2, 3)
    if not initial:
        yield "nominal_only", "redesign", ()
        yield "robust", "robust", ()


def cases(build, initial=False, segments=23):
    for seed, count in INITIAL if initial else HELD_OUT:
        if segments != 23:
            count = 32
        draws = np.random.default_rng(seed).uniform(-1, 1, (count, 26))
        for i, draw in enumerate(draws, 1):
            for plan, deck, tight in plans(initial):
                errors = draw.copy()
                errors[list(tight)] *= 0.5
                if plan == "nominal_only":
                    errors += NOMINAL_ONLY - REDESIGN.numpy()
                yield (seed, i, plan), (build, deck, segments, errors, 11 if initial else 41)


def measure(job):
    build, name, segments, errors, points = job
    rejection, gain, swr, _ = sweep(build, name, segments, errors, points=points)
    return rejection.min(), gain.min(), swr.max()


def swr_at_targets(job):
    build, name, segments, errors, _ = job
    return sweep(build, name, segments, errors, points=3)[2]


def check_variance(build, workers):
    """Measure SWR variance directly on the same draws used for the pass counts."""
    data = {name: [] for name, _, _ in plans(initial=True)}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("seed", "draw", "plan", "swr_430", "swr_435", "swr_440"))
    runs = ((key, job) for key, job in cases(build) if key[-1] in data)
    keys, jobs = zip(*runs, strict=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for key, swr in zip(keys, pool.map(swr_at_targets, jobs), strict=True):
            data[key[-1]].append(swr)
            writer.writerow((*key, *(f"{v:.9f}" for v in swr)))
    for name, values in data.items():
        summed = np.var(values, axis=0, ddof=1).sum()
        print(f"{name:20} sum of sample variances {summed:.8f}", file=sys.stderr)


def controls(build):
    # The control search has no deck of its own. Shift the starting deck to its cut list.
    nominal = NOMINAL_ONLY - REDESIGN.numpy()
    for name in ("redesign", "nominal_only", "robust"):
        deck = "robust" if name == "robust" else "redesign"
        delta = nominal if name == "nominal_only" else np.zeros(26)
        yield (name, "NEC2DX", 23, 41, 0), (build, deck, 23, delta, 41)
        for bias in (-1, 1):
            errors = delta + np.r_[np.full(14, bias), np.zeros(12)]
            yield (name, "NEC2DX", 23, 11, bias), (build, deck, 23, errors, 11)
    for n in (15, 19, 21, 23, 27):
        yield ("robust", "NEC2DX", n, 11, 0), (build, "robust", n, np.zeros(26), 11)
    yield ("robust", "Galerkin", 23, 11, 0), (None, "robust", 23, np.zeros(26), 11)


def margin_cases(build):
    """Check a single increase in the gain penalty threshold on new builds and three meshes."""
    seed = 20261221
    draws = np.random.default_rng(seed).uniform(-1, 1, (32, 26))
    for i, draw in enumerate(np.vstack((np.zeros(26), draws))):
        tight = draw.copy()
        tight[2:4] *= 0.5
        for plan, deck, delta in (
            ("redesign", "redesign", draw),
            ("first_directors", "redesign", tight),
            ("robust", "robust", draw),
            ("higher_gain", "margin", draw),
        ):
            for n in (19, 23, 27):
                yield (seed, i, plan, n), (build, deck, n, delta, 41)


def misses(metrics):
    rejection, gain, swr = np.asarray(metrics).T
    return np.column_stack((rejection < 25, gain < 16, swr > 1.5))


def report(data):
    baseline = ~misses(data["redesign"]).any(axis=1)
    print("plan                 builds  missed rear/gain/SWR  passed  gained/lost", file=sys.stderr)
    for name, entries in data.items():
        failures = misses(entries)
        passed = ~failures.any(axis=1)
        rear, gain, swr = failures.sum(axis=0)
        gained, lost = (passed & ~baseline).sum(), (~passed & baseline).sum()
        print(
            f"{name:20} {len(passed):6} {rear:8} {gain:4} {swr:4} {passed.sum():8}"
            f" {gained:6} {lost:4}",
            file=sys.stderr,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / ".build/reference")
    parser.add_argument("--workers", type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--swr", action="store_true", help="measure SWR variance at the three design frequencies"
    )
    mode.add_argument(
        "--controls", action="store_true", help="check nominal, biased and remeshed designs"
    )
    mode.add_argument(
        "--margin", action="store_true", help="test extra gain margin on 32 new draws"
    )
    mode.add_argument("--initial", action="store_true", help="replay the earlier 128 builds")
    mode.add_argument(
        "--segments",
        type=int,
        choices=(19, 23, 27),
        default=23,
        help="repeat the first 32 draws on 19 or 27 segments per element",
    )
    args = parser.parse_args()
    build = args.build.resolve()
    if args.swr:
        return check_variance(build, args.workers)
    columns = ("seed", "draw", "plan")
    runs = cases(build, args.initial, args.segments)
    if args.controls:
        columns = ("plan", "solver", "segments", "frequencies", "length_bias_mm")
        runs = controls(build)
    if args.margin:
        columns = (*columns, "segments")
        runs = margin_cases(build)
    paired = not (args.controls or args.margin)
    data = {name: [] for name, _, _ in plans(args.initial)}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow((*columns, "min_rejection_db", "min_realized_dbi", "max_swr"))
    keys, jobs = zip(*runs, strict=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for key, values in zip(keys, pool.map(measure, jobs), strict=True):
            if paired:
                data[key[-1]].append(values)
            writer.writerow((*key, f"{values[0]:.2f}", f"{values[1]:.9f}", f"{values[2]:.9f}"))
    if paired:
        report(data)


if __name__ == "__main__":
    main()
