"""Exchange two physical voltage distributions on tapered and single-step dipoles."""

from argparse import ArgumentParser
from dataclasses import replace
from itertools import product

import torch

from compatibility.validation import native
from experiments.solvers.validation import step, taper
from experiments.solvers.validation.controls import collect, write
from antsolve import DefaultSolver, parse_program
from antsolve.kernels import Plan
from antsolve.solvers.problem import Conditions, Sampling, Wires

from .band import sphere_w


def cases():
    for spec, uniform in taper.cases():
        yield "taper", (spec, uniform)
    for args in product((19, 14, 11), (1, 1.25, 2), (False, True), (1, 3)):
        yield "step", args


def problem(case):
    family, args = case
    if family == "step":
        at, left_mm, ek, parts = args
        plan, _, _, drives = step.system(at, left_mm, ek, parts)
        return f"step_{at}_{left_mm}", left_mm == 1, plan, [drives]

    spec, uniform = args
    model = parse_program(native.deck(spec)).executions[0].model
    if uniform:
        radius = min(w.radius for w in model.wires)
        model = replace(model, wires=tuple(replace(w, radius=radius) for w in model.wires))
    plan = Plan(model, kh=None)
    return (
        spec.name,
        uniform,
        plan,
        [taper.ports(plan, spec.mesh, width) for width in sorted({1, spec.mesh})],
    )


def measurements(system, sampling, drives):
    indices = torch.where((drives != 0).any(dim=1))[0]
    unit = tuple(sampling.voltage_on_segment(i + 1, 1.0) for i in indices.tolist())
    network = system.multiport(unit)
    v = drives[indices]
    y = v.mH @ network.admittance_s @ v
    state = network.excite(v[:, 0])
    z = 1 / y[0, 0].item()
    low, high = (sphere_w(state, n) for n in (12, 24))
    accepted = y[0, 0].real.item() / 2
    return dict(
        r_ohm=z.real,
        x_ohm=z.imag,
        accepted_w=accepted,
        radiation=high / accepted,
        angular_change=abs(1 - low / high),
        y12_real_mS=1000 * y[0, 1].real.item(),
        y12_imag_mS=1000 * y[0, 1].imag.item(),
        y21_real_mS=1000 * y[1, 0].real.item(),
        y21_imag_mS=1000 * y[1, 0].imag.item(),
        exchange_pct=(200 * (y[0, 1] - y[1, 0]).abs() / (y[0, 1] + y[1, 0]).abs()).item(),
    )


@torch.no_grad()
def measure(case):
    name, uniform, plan, pairs = problem(case)
    model = plan.m
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    system = DefaultSolver().prepare(
        Wires.from_model(model),
        sampling,
        model.f * 1e6,
        conditions=Conditions(extended_kernel=model.ek),
    )
    geometry = plan.geometry()
    lengths = geometry.length * geometry.wavelength
    return [
        dict(
            case=name,
            radii="uniform" if uniform else "stepped",
            kernel="ek" if model.ek else "thin",
            segments=plan.n,
            drive_m=lengths[drives[:, 0] != 0].sum().item(),
            **measurements(system, sampling, drives),
        )
        for drives in pairs
    ]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    write(collect(measure, cases(), parser.parse_args().jobs))
