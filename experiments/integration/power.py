"""Does more accurate integration resolve the passive box power discrepancy?"""

import csv
import sys

import torch

from experiments.galerkin import flux, observe
from experiments.galerkin.meshes import feeder
from necneo import Galerkin
from necneo.kernels import Plan
from necneo.solvers.problem import Sampling, Wires

from .study import Study


@torch.no_grad()
def compare():
    model = feeder(1, spacing=0.05).model
    plan = Plan(model)
    geometry = plan.geometry()
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    voltage = sampling.voltage_on_segment(plan.n, 1.0)
    currents, powers = [], []
    for solver in (Galerkin(), Study()):
        system = solver.prepare(Wires.from_model(model), sampling, model.f * 1e6)
        abc = system.excite((voltage,))._abc
        currents.append(abc)
        powers.append(observe.metrics(plan, geometry, abc=abc))
    for surface, field in ((16, 12), (24, 18)):
        grid = flux.box(model, True, 0.50, surface)
        upper = flux.outward(geometry, currents, grid, field)
        for method, read, flow in zip(("installed", "hybrid"), powers, upper, strict=True):
            accepted = 1e6 * read["accepted_w"]
            yield method, surface, field, accepted, 1e6 * read["radiated_w"] - accepted, flow


if __name__ == "__main__":
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(
        ["method", "surface_order", "field_order", "accepted_uW", "global_error_uW", "upper_uW"]
    )
    rows.writerows(compare())
