"""Independent feed and gradient estimates for the 41-segment GN 2 benchmark."""

import csv
import sys
from functools import partial
from pathlib import Path

import numpy as np
import torch

from antsolve import parse_program
from antsolve.kernels import NEC2, Plan, somnec
from antsolve.solvers import sinusoidal

from .guide_reference import _table, moved
from .overlap import _integrate, _rims
from .ports import _centered, _interaction
from .wire_reference import complex_t, real

DECK = Path(__file__).resolve().parents[2] / "benchmarks/models/horizontal_g2.nec"


def feed(plan, step, *, order):
    """Use the same mesh, trial coefficients and drive as the two timed solvers."""
    g = moved(plan, step * step.new_tensor([1000.0, 1.0]))
    trial = sinusoidal._trial(plan, g)
    drive = sinusoidal.means(g, trial)[20].numpy()
    t = trial.flatten(0, 1).numpy().astype(complex_t)
    a = g.radius[0].item()
    h = 2 * g.center[0, 2].item()
    T = g.length[0].item() / 2
    # Only the inner and upper grids occur. The receiver never reaches
    # the Norton branch. Cut the overlap at every intervening stencil.
    width = np.hypot(2 * T * plan.n, a)
    assert 0.18 < h < 0.2 and np.hypot(h, width) < 0.65 and np.arctan2(h, width) > 0.3490658504
    cuts = list(_rims(h, a, (0.2, 0.5), np.array([3, 5, 6, 8]) * 0.1745329252))
    k = real(NEC2.two_pi)
    scale = 1j * real(NEC2.eta) / (4 * np.arccos(real(-1)))
    axis = (1.0, 0.0, 0.0)

    def soil(x):
        rho = np.hypot(x, a)
        table = plan.sommerfeld.table
        _, _, erh, eph = _table(table, np.hypot(h, rho), np.arctan2(h, rho))
        return (erh * x**2 - eph * a**2) / rho**2

    def block(d):
        def wire(z):
            return scale * _interaction((k * d, 0, k * z), axis, axis, k * T, k * T, k * a, order)

        correction = _integrate(d, -T, T, T, a, order, soil, cuts)
        return wire(0) - plan.sommerfeld.frati * wire(h) - correction

    # The wire is uniform. Exchanging source and receiver transposes each block.
    line = np.stack([block(i * 2 * T) for i in range(plan.n)])
    lag = np.arange(plan.n)[:, None] - np.arange(plan.n)
    blocks = np.concatenate((line[:0:-1].transpose(0, 2, 1), line))[lag + plan.n - 1]
    local = blocks.transpose(0, 2, 1, 3).reshape(len(t), -1)
    matrix = (t.conj().T @ local @ t).astype(complex)
    return 1 / (drive @ np.linalg.solve(matrix, drive.conj()))


def controls():
    if np.finfo(real).nmant < 63:
        raise RuntimeError("the wire reference requires extended precision")
    model = parse_program(DECK.read_bytes()).executions[0].model
    table = somnec.generate(*model.soil, model.f)
    plan = Plan(model, kh=None, ground_table=table)
    zero = torch.zeros(2, dtype=torch.float64)
    for order in (12, 20, 28):
        evaluate = partial(feed, plan, order=order)
        value = evaluate(zero)
        # Richardson extrapolation of 10, 5 and 2.5 mm height changes,
        # and the same three step sizes in micrometres for the wire radius.
        first, second = _centered(evaluate, zero, [0.01, 0.01])
        yield order, value.real, value.imag, *first, *second


if __name__ == "__main__":
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(
        (
            "order",
            "r_ohm",
            "x_ohm",
            "dx_dh_ohm_m",
            "dx_da_ohm_mm",
            "refined_dx_dh_ohm_m",
            "refined_dx_da_ohm_mm",
        )
    )
    rows.writerows(controls())
