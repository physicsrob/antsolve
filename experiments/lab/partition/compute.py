"""Solve once per state. Cache the field for independent postprocessing."""

import argparse
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .model import MASKS, MHZ_PER_RATIO, Field, Model, active

EPS = 2.3
ORDER = 16
STEPS = (1 - np.cos(np.arange(ORDER + 1) * np.pi / ORDER)) / 2
NU = 1 - 1 / EPS
CASES = {"bare": ("flush", 1.0), "eps20": ("flush", 2.0), **{c: (c, EPS) for c in MASKS}}
FIXED = ("bare", "flush", "tips4", "tips8", "eps20", "film")
POINTS = (40, 42, 44, 46)


def read(folder, label):
    with np.load(folder / (label + ".npz"), allow_pickle=False) as disk:
        return Field(**{k: (v if k == "q" else v.item()) for k, v in disk.items()})


def store(folder, label, calculate):
    target = folder / (label + ".npz")
    if target.exists():
        return read(folder, label)
    result = calculate()
    with target.with_suffix(".tmp").open("wb") as file:
        np.savez(file, **asdict(result))
    target.with_suffix(".tmp").replace(target)
    print(label, f"{result.mhz:.6f} MHz  {1000 * result.y:.6f} mS", flush=True)
    return result


def crossing(m, geometry, initial):
    case, eps = geometry
    f = initial
    for _ in range(7):
        x = m.solve(case, eps, f)
        if not x.dy.imag < 0 or not 585 < f < 730:
            raise ValueError(f"left the descending crossing for {case}, {eps}, {f}")
        update = -x.y.imag / x.dy.imag
        if abs(update) < 1e-5:
            return x
        f += update
    raise ValueError(f"unresolved crossing for {case} and {eps}")


def name(i):
    if i == 0:
        return "bare"
    return "flush" if i == ORDER else f"step{i:02}"


def track(m, folder):
    f = 0.475 * MHZ_PER_RATIO
    for i, t in enumerate(STEPS):
        eps = 1 / (1 - NU * t)
        x = store(folder, name(i), lambda: crossing(m, ("flush", eps), f))
        if i < ORDER:
            dydt = NU * eps**2 * m.local(x).sum()
            f = x.mhz - (STEPS[i + 1] - t) * dydt.imag / x.dy.imag


def changes(m, folder):
    flush = read(folder, "flush")
    local = m.local(flush)
    for key, geometry in CASES.items():
        if key in ("flush", "bare"):
            continue
        case, eps = geometry
        inverse = np.where(active(case), 1 / eps, 1.0)
        # One linear prediction in inverse permittivity, followed by Newton.
        dy = -(local * EPS**2 * (inverse - 1 / EPS)).sum()
        f = flush.mhz - dy.imag / flush.dy.imag
        store(folder, key, lambda: crossing(m, geometry, f))


def refine(m, folder):
    for key in ("bare", "flush", "feed1", "feed4", "tips1", "tips4", "tips8", "film"):
        f = read(folder, key).mhz
        store(folder, "fine_" + key, lambda: crossing(m, CASES[key], f))


def fixed(m, folder):
    for point in POINTS:
        f = MHZ_PER_RATIO * point / 100
        for key in FIXED:
            store(folder, f"x{point}_{key}", lambda: m.solve(*CASES[key], f))


def perturb(m, folder):
    f = read(folder, "flush").mhz
    for sign in (-1, 1):
        h = sign * 0.002
        store(folder, f"frequency{sign}", lambda: m.solve("flush", EPS, f + sign * 0.02))
        store(folder, f"uniform{sign}", lambda: m.solve("flush", EPS + h, f))
        for name in ("feed1", "tips4", "film"):
            store(
                folder, f"local_{name}{sign}", lambda: m.solve("flush", EPS, f, perturb=(name, h))
            )


if __name__ == "__main__":
    runs = dict(track=track, changes=changes, refine=refine, fixed=fixed, perturb=perturb)
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("study", choices=runs)
    args = cli.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    runs[args.study](Model(2 if args.study == "refine" else 1), args.folder)
