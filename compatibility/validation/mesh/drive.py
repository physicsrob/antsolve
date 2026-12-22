"""Exploratory fixed field versus fixed source-segment controls. See drive.md."""

import csv
from dataclasses import replace
import sys

import numpy as np
import torch

from antsolve.kernels import Plan

from .evaluate import far
from .fixtures import NAMES
from .regions import outward, samples
from .subdivision import refined


def drives(name):
    """All models have a summed voltage of 1 V on the original driven wire."""
    original = refined(name, 1)
    ((tag, local, voltage),) = original.sources
    if voltage != 1:
        raise ValueError("expected the single real unit drive")
    yield 1, "single", original
    for k in (2, 3, 4):
        yield k, "single", refined(name, k)
        wires = tuple(replace(w, n=w.n * k) for w in original.wires)
        children = tuple((tag, (local - 1) * k + j + 1, voltage / k) for j in range(k))
        uniform = replace(original, wires=wires, sources=children)
        yield k, "distributed", uniform
        if k == 3:
            yield k, "narrow", replace(uniform, sources=((tag, children[1][1], voltage),))


def work(plan, g, abc):
    """Refer currents to the 1 V drive, then integrate work for the same field profile."""
    v = plan.voltage
    a, _, c = abc
    angle = plan.profile.pi * g.length
    center = (v.conj() * (a + c)).sum().item()
    mean = (v.conj() * (a + c * torch.sin(angle) / angle)).sum().item()
    if abs(v.sum().item() - 1) > 1e-12 or center.real <= 0:
        raise ValueError("expected positive accepted power and 1 V total in phase")
    return 1 / center, center.real / 2, mean.real / 2


def measure(name, model):
    plan = Plan(model)
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    width = (g.length[plan.feeds].sum() * g.wavelength).item()
    z, accepted, integrated = work(plan, g, abc)
    _, radiated = far(plan, g, abc, 24)
    boxes = [outward(plan, g, abc, samples(name, False, n)) for n in (8, 16)]
    return (
        width,
        z.real,
        z.imag,
        accepted,
        integrated,
        radiated,
        100 * (radiated / accepted - 1),
        *boxes,
    )


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        (
            "case factor drive segments width_m R_ohm X_ohm accepted_W "
            "integrated_work_W far_W defect_pp source8_W source16_W"
        ).split()
    )
    for name in NAMES:
        for k, drive, model in drives(name):
            row = measure(name, model)
            if not np.isfinite(row).all():
                raise ValueError((name, k, drive))
            writer.writerow([name, k, drive, model.n, *(f"{v:.12g}" for v in row)])
        print(f"Finished {name}", file=sys.stderr)


if __name__ == "__main__":
    main()
