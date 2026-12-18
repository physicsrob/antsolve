"""Historical direct-integration control for the wire formulation study."""

from dataclasses import dataclass

import torch

from necneo.kernels import NEC2, Geometry, Plan
from necneo.solvers.sinusoidal import _local_fields, _response, _slices, _trial, means


@dataclass(frozen=True)
class Solution:
    matrix: torch.Tensor
    rhs: torch.Tensor
    coeff: torch.Tensor
    abc: tuple[torch.Tensor, torch.Tensor, torch.Tensor]


def _system(plan, g, trial, testing, order, source_order):
    n = plan.n
    if testing == "center":
        s = torch.zeros_like(g.length[:, None])
        rhs = plan.voltage / g.length
        h = torch.cat([_response(g, i, s[i], source_order) for i in _slices(n, 1)])
        return h.reshape(n, 3 * n) @ trial.reshape(3 * n, n), rhs
    if testing != "galerkin":
        raise ValueError("expected 'center' or 'galerkin'")
    # Preserve the original free-space research comparison against direct
    # field integration, before reciprocal averaging of the two quadratures.
    h, _ = _local_fields(plan, g, trial, order, source_order)
    t = trial.flatten(0, 1)
    return t.mH @ h @ t, means(g, trial).mH @ plan.voltage


def solve(plan: Plan, g: Geometry, *, testing="galerkin", order=12, source_order=8):
    """Reproduce the free-space study with center or direct integral testing.

    The direct test keeps its original receiver quadrature. The Galerkin
    solver uses galerkin_map to average the reciprocal pair of quadratures.
    """
    if plan.ground != -1 or plan.m.loads or plan.ek or plan.profile != NEC2 or plan.m.ge == 1:
        raise ValueError("expected ordinary, unloaded NEC-2 wires in free space")
    if g.length.ndim != 1 or not torch.all(g.radius == g.radius[0]):
        raise ValueError("expected a single geometry with uniform wire radius")
    trial = _trial(plan, g)
    matrix, rhs = _system(plan, g, trial, testing, order, source_order)
    coeff = torch.linalg.solve(matrix, rhs)
    center, b, c = (trial @ coeff).unbind(1)
    return Solution(matrix, rhs, coeff, (center - c, b, c))
