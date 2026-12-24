"""Compare the order of summation for endpoint charges on a single straight wire.

Run python -m tests.reference.wire.contacts on one CPU thread.
"""

from math import pi

import torch

from antsolve import parse_program
from antsolve.kernels import Plan
from antsolve.solvers import sinusoidal
from antsolve.solvers.integrals.parallel import parallel

from .control import reactions
from .quadrature import basis, integrate


def _band(n, grouped):
    """Use the analytical rule on the diagonal and first off-diagonal."""

    def ordered(delta, u, v, S, T, radius):
        args = delta, u, v, S, T, radius
        i, j = torch.triu_indices(n, n, device=S.device)
        band = j <= i + 1
        deferred = None
        if grouped:
            # n segments have n + 1 distinct nodes. Match the two local
            # ends by their node number, independent of coordinate rounding.
            ends = torch.arange(2, device=S.device)
            left = i[band, None] + ends
            right = j[band, None] + ends
            deferred = left[:, :, None] == right[:, None, :]
        result = delta.new_empty((len(i), 3, 3), dtype=torch.complex128)
        result[band] = parallel(*(x[band] for x in args), defer=deferred)
        result[~band] = integrate(*(x[~band] for x in args))
        return result

    return ordered


def _charges(g, trial):
    """Signed current sum per physical node, including both open ends."""
    side = g.center.new_tensor([-1.0, 1.0])
    s = (sinusoidal.K / 2) * g.length[:, None] * side
    tr = (basis(s) * side[:, None]).to(trial.dtype) @ trial
    return torch.cat((tr[:1, 0], tr[:-1, 1] + tr[1:, 0], tr[-1:, 1]))


def matrix(plan, g, trial, method):
    """Project the uniform straight wire in the two fixtures below."""
    assert len(plan.m.wires) == 1 and plan.ground in (-1, 1)
    assert torch.all(g.radius == g.radius[0])
    assert torch.all(g.direction == g.direction[0])
    assert torch.all(g.length <= 0.7 / sinusoidal.K)
    if method not in ("hybrid", "endpoints", "grouped"):
        raise ValueError(method)
    rule = integrate if method == "hybrid" else _band(plan.n, method == "grouped")
    h = reactions(g, rule)
    if plan.ground == 1:
        h = h - reactions(g, image=True)
    t = trial.flatten(0, 1)
    projected = t.mH @ ((h + h.mT) / 2) @ t
    if method == "grouped":
        b = _charges(g, trial)
        a = sinusoidal.K * g.radius[0]
        scale = 1j * sinusoidal.NEC2.eta / (4 * pi)
        projected = projected - (scale * torch.exp(-1j * a) / a) * (b.mH @ b)
    return projected


def fixture(path):
    plan = Plan(parse_program(path.read_bytes()).executions[0].model)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    mean = sinusoidal.means(g, trial)[plan.n // 2]
    return plan, g, trial, mean
