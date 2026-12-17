"""Reproduce a fixed-topology derivative failure at a historical KH transition."""

import csv

import numpy as np
import torch

from ..reference.models import RESULTS, corpus
from ..tensor.wire import Plan


def slope(plan, separation, order):
    d = torch.tensor(separation, dtype=torch.float64, requires_grad=True)
    shift = plan.alg.arr([[0, 0, 0], [1, 0, 0]]) * (d - 0.2)
    g = plan.geometry(starts=plan.starts + shift, ends=plan.ends + shift)
    _, _, _, (a, _, c) = plan.solve(g, order=order)
    z = 1 / (a + c)[plan.feeds[0]]
    return float(z.real.detach()), float(torch.autograd.grad(z.real, d)[0])


def rows():
    m = dict(corpus())["pair"]
    for kh in (1.0, None):
        p = Plan(m, "cpu", kh=kh)
        # Co-height, equal-radius segment pairs cross KH simultaneously here.
        threshold = np.sqrt(p.geometry().wavelength.item() ** 2 - 0.001**2)
        for order in ("legacy", "moment"):
            value, derivative = slope(p, threshold, order)
            for step in [1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8]:
                plus, _ = slope(p, threshold + step, order)
                minus, _ = slope(p, threshold - step, order)
                numerical = (plus - minus) / (2 * step)
                yield dict(
                    kh=kh or "disabled",
                    order=order,
                    offset_m=threshold,
                    h=step,
                    R=value,
                    automatic=derivative,
                    central=numerical,
                    jump=plus - minus,
                    relative=abs(numerical / derivative - 1),
                )


if __name__ == "__main__":
    with open(RESULTS / "boundaries.csv", "w") as f:
        for i, row in enumerate(rows()):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
