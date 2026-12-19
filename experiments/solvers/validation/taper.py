"""Check energy, reciprocity and the EK point-field integral on two stepped dipoles."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from dataclasses import replace
from multiprocessing import get_context

import torch

from compatibility.validation import native, protocol
from experiments.galerkin import observe
from necneo import parse_program
from necneo.kernels import Plan
from necneo.solvers import sinusoidal
from necneo.solvers.integrals import assembly

from .controls import write
from .passive import _nodes


def point_field(plan, g, trial, order):
    """Direct EFLD projection at off-center points of the original PEC tapers."""
    if plan.ground != -1 or not plan.ek or plan.kh is not None:
        raise ValueError("expected a free-space EK model with no cutoff")
    probe = copy(plan)
    probe.profile = replace(plan.profile, romberg_tolerance=1e-8)
    n = plan.n
    h = g.length[:, None] / 2
    s, weights = _nodes(-h, h, g.radius[:, None], order)
    phase = s * plan.profile.two_pi
    basis = torch.stack((torch.ones_like(s), phase.sin(), phase.cos() - 1), -1)
    tests = (weights[..., None] * basis).to(trial.dtype) @ trial
    result = trial.new_zeros(n, 3 * n)
    # Give every probe a separate ID to bypass the center-only self rule.
    owners = torch.arange(n).repeat_interleave(s.shape[1])
    for rows in torch.arange(s.numel()).split(max(1, 16384 // n)):
        axis = g.direction[owners[rows]]
        centers = g.center[owners[rows]] + axis * s.flatten()[rows, None]
        grid = replace(
            g,
            center=torch.cat((g.center, centers)),
            direction=torch.cat((g.direction, axis)),
            radius=torch.cat((g.radius, g.radius[owners[rows]])),
        )
        probe.idx = torch.arange(n + len(rows))
        direct, _ = probe._interactions(grid, slice(n, None), "legacy", False, sources=slice(n))
        a, b, c = direct
        field = torch.stack((-a, -b, a - c), -1).flatten(1)
        result += tests.flatten(0, 1)[rows].mH @ field
    return result @ trial.flatten(0, 1)


def ports(plan, parts, count):
    """Vary the center interval, hold the right interval fixed and drive each with 1 V."""
    voltages = plan.voltage.new_zeros(plan.n, 2)
    start = plan.feeds[0] - count // 2
    voltages[start : start + count, 0] = 1 / count
    right = torch.where(plan.wid == len(plan.m.wires) // 2 + 1)[0]
    voltages[right[:parts], 1] = 1 / parts
    return voltages


def evaluate(plan, g, trial, matrix, voltages):
    weights = sinusoidal.means(g, trial).mH @ voltages
    x = torch.linalg.solve(matrix, weights)
    y = weights.mH @ x
    coeff = x[:, 0]
    center, b, c = (trial @ coeff).T
    driven = copy(plan)
    driven.voltage = voltages[:, 0]
    read = observe.metrics(driven, g, abc=(center - c, b, c))
    accepted = read["accepted_w"]
    torch.testing.assert_close(
        y[0, 0].real / 2, y.real.new_tensor(accepted), rtol=1e-10, atol=1e-14
    )

    def work(z):
        return (torch.vdot(coeff, z @ coeff).real / (2 * accepted)).item()

    return dict(
        drive_m=(g.length[driven.voltage != 0].sum() * g.wavelength).item(),
        r_ohm=read["r_ohm"],
        x_ohm=read["x_ohm"],
        accepted_w=accepted,
        radiation=read["radiated_w"] / accepted,
        symmetric=work((matrix + matrix.mT) / 2),
        skew=work((matrix - matrix.mT) / 2),
        y12_real_mS=1000 * y[0, 1].real.item(),
        y12_imag_mS=1000 * y[0, 1].imag.item(),
        y21_real_mS=1000 * y[1, 0].real.item(),
        y21_imag_mS=1000 * y[1, 0].imag.item(),
        exchange_pct=(200 * (y[0, 1] - y[1, 0]).abs() / (y[0, 1] + y[1, 0]).abs()).item(),
    )


def measure(case):
    t, uniform = case
    model = parse_program(native.deck(t)).executions[0].model
    if uniform:
        radius = min(w.radius for w in model.wires)
        model = replace(model, wires=tuple(replace(w, radius=radius) for w in model.wires))
    plan = Plan(model, kh=None)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    rows = []
    reference = None
    rules = [("analytic", 12)]
    if not uniform and plan.ek:
        rules.append(("analytic", 24))
        if t.mesh == 1:
            rules.extend([("field", 12), ("field", 20)])
    for rule, order in rules:
        if rule == "field":
            matrix = point_field(plan, g, trial, order)
        else:
            projected, _ = assembly.wire_map(plan, g, trial, order)
            matrix = projected @ trial.flatten(0, 1)
        if reference is None:
            reference = matrix
        for count in (1, 3) if t.mesh == 3 else (1,):
            rows.append(
                dict(
                    case=t.name,
                    radii="uniform" if uniform else "stepped",
                    rule=rule,
                    order=order,
                    matrix_change=((matrix - reference).norm() / reference.norm()).item(),
                    **evaluate(plan, g, trial, matrix, ports(plan, t.mesh, count)),
                )
            )
    return rows


def cases():
    for t in protocol.trials():
        if t.family == "taper" and "_pec_" in t.variant:
            yield t, False
            if t.variant.endswith("_ek"):
                yield t, True


def rows(jobs):
    if jobs == 1:
        for case in cases():
            yield from measure(case)
    else:
        with ProcessPoolExecutor(jobs, mp_context=get_context("spawn")) as pool:
            for result in pool.map(measure, cases()):
                yield from result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    write(rows(parser.parse_args().jobs))
