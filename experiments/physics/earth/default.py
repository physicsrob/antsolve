"""Measure just the shipped reflected wire matrix, including its cylinder term."""

from dataclasses import replace

import torch

from antsolve import parse_program
from antsolve.kernels import Plan, somnec
from antsolve.solvers.sinusoidal import open_trial
from antsolve.solvers.integrals import assembly, cylinder

from .tube import NORM


def prescribed(height, eps, *, check_order=None):
    """Return reflected reaction and log-height derivative, then two controls."""
    text = f"""CE
GW 1 1 -.01 0 {height} .01 0 {height} .001
GE
GN 2 0 0 0 {eps.real} {-eps.imag / 59.96}
FR 0 1 0 0 299.8
EX 0 1 1 0 1
XQ
EN
"""
    model = parse_program(text).executions[0].model
    table = somnec.generate(*model.soil, model.f)
    if abs(table.epsc - eps) > 1e-8:
        raise ValueError("material normalization mismatch")
    plan = Plan(model, kh=None, ground_table=table)
    g = plan.geometry()
    h = g.center.new_tensor(height)
    current = open_trial(plan, g).reshape(3)
    expected = torch.tensor([1, 0, 1 / NORM], dtype=torch.complex128)
    torch.testing.assert_close(current, expected, rtol=1e-8, atol=1e-12)

    def value(z, order=12):
        offset = (z - h) * g.center.new_tensor([0, 0, 1])
        geo = replace(g, center=g.center + offset)
        reflected = assembly.fields(plan, geo, order=order)[1]
        reflected = cylinder.correct(reflected, geo, image=True, soil=plan, order=order)
        return current @ reflected @ current

    work = torch.stack(torch.func.jvp(value, (h,), (h,))).numpy()
    if check_order is None:
        return work
    table = assembly._ground(plan, g, 12, paired=True)
    return work, (current @ table @ current).item(), value(h, order=check_order).item()
