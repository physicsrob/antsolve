"""Recalculate direct round-loop admittances and power budgets."""

import argparse
import csv
import sys

from .model import C, LOADS, SETTINGS, SOLVER_C, solve
from .samples import dots, probe, window


def record(load, variant, role, x):
    from necneo.solvers.joint import ring_current

    result = solve(load, x, variant)
    y = 1000 * result.current.item()
    body = result.currents[0]
    seam = ring_current(body, [0, body.surface.panels - 1], [0, 1])
    if seam[0] != seam[1]:
        raise ArithmeticError("discontinuous current at the closure")
    return dict(
        load=load,
        variant=variant,
        role=role,
        x=x,
        MHz=x * C / LOADS[load].perimeter / 1e6,
        solver_MHz=x * SOLVER_C / LOADS[load].perimeter / 1e6,
        G_mS=y.real,
        B_mS=y.imag,
        seam_mA=1000 * abs(seam[0].item()),
        accepted_mW=1000 * result.accepted_power.item(),
        radiated8_mW=1000 * result.radiated_power(order=8).item(),
        radiated_mW=1000 * result.radiated_power(order=12).item(),
        heat_mW=1000 * result.dissipated_power(order=12).item(),
        residual=result.relative_residual,
    )


BRACKETS = {
    "jacket": (0.93, 1.02),
    "bare": (1.07, 1.15),
    "empty": (1.085, 1.112),
    "ptfe": (1.057, 1.087),
    "high": (0.982, 1.008),
}
GEOMETRY = ("tight", "wide", "short", "long")


def crossing(evaluate, bracket):
    """Directly solve at each secant proposal and retain the enclosing trials."""

    def reactance(row):
        return (1000 / complex(row["G_mS"], row["B_mS"])).imag

    lo, hi = bracket
    left, right = evaluate("bracket", lo), evaluate("bracket", hi)
    yield left
    yield right
    a, b = reactance(left), reactance(right)
    if not (lo < hi and a < 0 < b):
        raise ValueError("no descending B zero in the designated bracket")
    for _ in range(8):
        slope = (b - a) / (hi - lo)
        x = lo - a / slope
        if not lo < x < hi:
            raise ArithmeticError("proposal left the bracket")
        trial = evaluate("trial", x)
        value = reactance(trial)
        if abs(value / slope) < 1e-5 and abs(trial["B_mS"]) < 0.005:
            yield {**trial, "role": "zero"}
            return
        yield trial
        if value > 0:
            hi, b = x, value
        else:
            lo, a = x, value
    raise ArithmeticError("unresolved descending B zero")


def calculations(load, variant, task, *, compute=record):
    def evaluate(role, x):
        return compute(load, variant, role, x)

    if task == "zero":
        yield from crossing(evaluate, BRACKETS[load])
    elif task == "probe":
        yield evaluate("probe", probe(load))
    elif task == "window":
        for x in window(load):
            yield evaluate("window", x)
    elif task == "points" and load != "bare":
        for role, x, _ in dots(load):
            yield evaluate(role, x)
    elif task == "control" and load in ("bare", "empty"):
        for other in ("jacket",) if load == "bare" else ("ptfe", "high"):
            for role, x, _ in dots(other):
                if role != "flank":
                    yield evaluate(f"omit-{other}", x)
    else:
        raise ValueError(f"no {task} for {load}")


def jobs():
    """Run compact sensitivity checks separately from the measured points."""
    for load in LOADS:
        if load != "bare":
            yield load, "points", ("main",)
        yield load, "zero", ("main",)
        if load in ("bare", "empty"):
            yield load, "control", ("main",)
        if load in ("ptfe", "high"):
            yield load, "probe", ("fine",)
            yield load, "zero", ("fine",)
        if load in ("jacket", "high"):
            yield load, "window", ("main",)
            yield load, "probe", ("axial", "angular", "order")
            yield load, "probe", (*GEOMETRY, "copper")
        if load == "jacket":
            yield load, "zero", GEOMETRY


def study(requests, *, compute=record):
    for load, task, variants in requests:
        for variant in variants:
            yield from calculations(load, variant, task, compute=compute)


def main():
    import torch

    requests = jobs()
    if len(sys.argv) > 1:
        cli = argparse.ArgumentParser(
            description=__doc__, epilog="Omit all arguments for a full replay."
        )
        cli.add_argument("load", choices=LOADS)
        cli.add_argument(
            "task", choices=("points", "control", "zero", "probe", "window")
        )
        cli.add_argument("variant", nargs="+", choices=SETTINGS)
        args = cli.parse_args()
        requests = [(args.load, args.task, args.variant)]
    torch.set_num_threads(1)
    writer = None
    with torch.no_grad():
        for row in study(requests):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
