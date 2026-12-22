"""Reduced wire checks for the two three-way nodes in the fan surface example."""

from dataclasses import replace
from math import dist, pi, sin
from pathlib import Path

import numpy as np
import torch

from experiments.galerkin import observe, run
from antsolve import parse_program
from antsolve.kernels import NEC2, Plan

DECK = Path(__file__).resolve().parents[2] / "benchmarks/models/fan_60.nec"


def _arm(wire, level, grade):
    count = 10 if wire.tag in (2, 4) else 6
    if grade == "uniform":
        yield replace(wire, n=(count + 1) * level)
        return
    if grade not in ("collar", "graded"):
        raise ValueError("unknown arm grading")
    # Same 1.5 mm transition and subsequent cuts as the polygonal fan.
    h = 0.0015 / dist(wire.a, wire.b)
    start = tuple(a + h * (b - a) for a, b in zip(wire.a, wire.b, strict=True))
    yield replace(wire, n=level, b=start)
    prev = start
    n = count * level
    if grade == "collar":
        yield replace(wire, n=n, a=start)
        return
    for j in range(1, n + 1):
        t = sin(pi * j / (2 * n)) ** 2
        point = (
            wire.b if j == n else tuple(a + t * (b - a) for a, b in zip(start, wire.b, strict=True))
        )
        yield replace(wire, n=1, a=prev, b=point)
        prev = point


def model(level, grade, shoulder, drive):
    """Retain all four fan arms. Drive only x = -5 to +5 mm of the 20 mm bridge."""
    (job,) = parse_program(DECK.read_bytes()).executions
    bridge, *arms = job.model.wires
    a, b = (-0.005, 0.0, 0.0), (0.005, 0.0, 0.0)
    wires = (
        replace(bridge, tag=6, n=shoulder, b=a),
        replace(bridge, n=drive, a=a, b=b),
        replace(bridge, tag=7, n=shoulder, a=b),
        *(span for arm in arms for span in _arm(arm, level, grade)),
    )
    sources = tuple((1, j + 1, 1 / drive) for j in range(drive))
    return replace(job.model, wires=wires, sources=sources)


def endpoints(g, abc):
    """Outward from each endpoint into the segment, in amperes."""
    a, b, c = abc
    phase = NEC2.two_pi * g.length / 2
    base = a + c - 2 * c * (phase / 2).sin().square()
    tilt = b * phase.sin()
    return torch.stack((base - tilt, -base - tilt), dim=1)


@torch.no_grad()
def measure(level, grade, shoulder, drive, method, fine=False):
    plan = Plan(model(level, grade, shoulder, drive))
    g = plan.geometry()
    sol = run.solve(plan, g, method, fine=fine)
    abc = sol.currents["abc"]
    ends = endpoints(g, abc)

    def first(tag):
        return int(np.flatnonzero(plan.tags == tag)[0])

    left = ends[[first(tag) for tag in (2, 3, 6)], 0]
    right = torch.stack((ends[first(4), 0], ends[first(5), 0], ends[first(7) + shoulder - 1, 1]))
    info = dict(
        level=level,
        grade=grade,
        shoulder=shoulder,
        drive=drive,
        method=method,
        test_order=(18 if fine else 12) if method == "galerkin" else 0,
        source_order=12 if fine else 8,
        segments=plan.n,
        min_length_radius=float((g.length / g.radius).min()),
        solve_rel=float((sol.matrix @ sol.coeff - sol.rhs).norm() / sol.rhs.norm()),
        condition=float(torch.linalg.cond(sol.matrix)),
        peak_end_a=float(ends.abs().max()),
        kcl_left_a=float(abs(left.sum())),
        kcl_right_a=float(abs(right.sum())),
        mirror_error_a=float((left + right).abs().max()),
    )
    for key, value in zip(("main", "branch", "bridge"), right.tolist(), strict=True):
        info[f"{key}_real_a"] = value.real
        info[f"{key}_imag_a"] = value.imag
    return {**info, **observe.metrics(plan, g, abc=abc, phi90=pi / 2)}


def cases():
    for method in ("center", "galerkin"):
        for level in (1, 2, 3, 4):
            for grade in ("uniform", "collar", "graded"):
                yield level, grade, 2 * level, 2 * level, method, False
        for level in (2, 4):
            yield level, "graded", 2 * level, 2 * level, method, True
        for n in (1, 8):
            yield 2, "graded", 4, n, method, False
            yield 2, "graded", n, 4, method, False


if __name__ == "__main__":
    torch.set_num_threads(1)
    run.write(measure(*case) for case in cases())
