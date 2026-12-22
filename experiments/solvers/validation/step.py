"""Reduce the W4RNL reciprocity failure to one change of radius."""

from argparse import ArgumentParser
from dataclasses import replace
from itertools import product

import torch

from antsolve import Model, Wire
from antsolve.kernels import Plan
from antsolve.solvers import sinusoidal
from experiments.integration.study import line_map
from antsolve.solvers.integrals import assembly
from antsolve.solvers.integrals.edges import basis
from antsolve.solvers.integrals.source import EK_RATIO, SCALE, charge_potential

from .controls import write
from .taper import evaluate


def system(step, left_mm, ek, parts):
    point = (-0.25 + step * 0.5 / 21, 0, 0)
    wires = (
        Wire(1, parts * step, (-0.25, 0, 0), point, left_mm * 1e-3),
        Wire(2, parts * (21 - step), point, (0.25, 0, 0), 0.001),
    )
    sources = tuple((0, 10 * parts + i + 1, 1 / parts) for i in range(parts))
    plan = Plan(Model(wires, sources, 300, ek=ek), kh=None)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    voltages = plan.voltage.new_zeros(plan.n, 2)
    voltages[:, 0] = plan.voltage
    voltages[15 * parts : 16 * parts, 1] = 1 / parts
    return plan, g, trial, voltages


def measure(step, left_mm, ek, parts):
    plan, g, trial, voltages = system(step, left_mm, ek, parts)
    tested, _ = line_map(plan, g, trial)
    return dict(
        step=step,
        left_mm=left_mm,
        kernel="ek" if ek else "thin",
        segments=plan.n,
        **evaluate(plan, g, trial, tested @ trial.flatten(0, 1), voltages),
    )


def junction(g, trial, right):
    """Receiver-end term at the only interior change of radius, before averaging."""
    k = sinusoidal.K
    signs = g.length.new_tensor([-1.0, 1.0])
    phase = k * g.length[:, None] * signs / 2
    trace = signs[:, None] * basis(phase)
    # Keep each computed end current, including any small continuity residual.
    idx = [right - 1, right]
    ends = trace[idx, [1, 0]].to(trial.dtype)
    current = torch.einsum("ij,ijk->ik", ends, trial[idx])
    q = g.center[idx] - signs[:, None] * g.length[idx, None] * g.direction[idx] / 2
    r = g.radius[idx]
    own = charge_potential(g, q, r, trace, 12)
    shared = charge_potential(g, q, r.mean().expand_as(r), trace, 12)
    delta = (own - shared).flatten(1) @ trial.flatten(0, 1)
    return (SCALE / k) * current.mH @ delta


def terms(step, left_mm, parts):
    plan, g, trial, voltages = system(step, left_mm, True, parts)
    t = trial.flatten(0, 1)
    tested, means = line_map(plan, g, trial)
    z = tested @ t
    drive = means.mH @ voltages
    torch.testing.assert_close(drive.imag, torch.zeros_like(drive.imag))
    x = torch.linalg.solve(z, drive)
    y = drive.mT @ x
    ordinary = Plan(replace(plan.m, ek=False), kh=None)
    field, _ = assembly.fields(ordinary, g)
    raw = t.mH @ field @ t
    jump = junction(g, trial, step * parts)
    common = raw - jump
    reference = t.mH @ assembly._reciprocal(ordinary, g, field, 12) @ t
    torch.testing.assert_close((common + common.mT) / 2, reference, rtol=1e-10, atol=1e-8)
    blocks = {"jump": EK_RATIO * jump, "common": EK_RATIO * common, "extended": z - EK_RATIO * raw}
    total = 0
    for name, matrix in blocks.items():
        skew = (matrix - matrix.mT) / 2
        transfer = 2 * x[:, 0] @ skew @ x[:, 1]
        total = total + transfer
        work = torch.vdot(x[:, 0], skew @ x[:, 0]).real / y[0, 0].real
        yield dict(
            step=step,
            left_mm=left_mm,
            segments=plan.n,
            term=name,
            real_mS=1e3 * transfer.real.item(),
            imag_mS=1e3 * transfer.imag.item(),
            skew_work=work.item(),
        )
    torch.testing.assert_close(total, y[1, 0] - y[0, 1], rtol=1e-9, atol=1e-13)


def rows():
    for args in product((19, 14, 11), (1, 1.25, 2), (False, True), (1, 3)):
        yield measure(*args)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--terms", action="store_true", help="split the two-port EK transfer discrepancy"
    )
    if parser.parse_args().terms:
        cases = product((19, 14, 11), (1, 1.25, 2), (1, 3))
        write(row for case in cases for row in terms(*case))
    else:
        write(rows())
