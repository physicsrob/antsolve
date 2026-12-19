"""Use candidate wire interactions in the existing Galerkin solve, opt-in only."""

from math import pi

import torch

from necneo import Galerkin
from necneo.solvers import kernels, sinusoidal
from necneo.solvers.problem import Conditions

from .pairs import integrate


def reactions(g, rule=integrate, *, image=False):
    """Return local reactions in ohms, before testing and junction correction."""
    n = len(g.length)
    k = sinusoidal.K
    radius = k * g.radius
    uniform = (
        not radius.requires_grad
        and torch.autograd.forward_ad.unpack_dual(radius).tangent is None
        and torch.all(radius == radius[0])
    )
    i, j = torch.triu_indices(n, n, device=g.center.device)
    center, direction = g.center, g.direction
    if image:
        flip = center.new_tensor([1.0, 1.0, -1.0])
        center, direction = center * flip, direction * flip
    h = k / 2 * g.length
    pair = k * (g.center[i] - center[j]), g.direction[i], direction[j], h[i], h[j]
    blocks = rule(*pair, radius[i])
    # Reverse the integral by interchanging basis indices. Use the same
    # integration order in both directions, including for a perfect image.
    # A variable radius needs both evaluations even at equal primal values.
    reverse = blocks if uniform else rule(*pair, radius[j])
    square = blocks.new_empty((n, n, 3, 3))
    square[i, j] = blocks
    square[j, i] = reverse.mT
    return (1j * sinusoidal.NEC2.eta / (4 * pi)) * square.transpose(1, 2).reshape(3 * n, 3 * n)


def hybrid(plan, g, trial, *, rule=integrate):
    """Change only the local reduced wire integral. Leave testing to the solver."""
    h = reactions(g, rule)
    if plan.ground == 1:
        h = h - reactions(g, rule, image=True)
    return sinusoidal._test_fields(plan, g, trial, h, None, 12)


class _System(kernels.Integrated):
    def __init__(self, *args, test, **kwargs):
        self.test = test
        super().__init__(*args, **kwargs)

    def _wire_map(self):
        plan = self.plan
        if plan.ek or plan.kh is not None or plan.ground not in (-1, 1):
            raise ValueError("study requires reduced wires in free space or over perfect ground")
        return self.test(plan, self.geometry, self.trial)

    def saved_operator(self, *, native):
        raise ValueError("integration study cannot export saved systems")


class Study(Galerkin):
    """Compare integration rules on the same geometry without global patches."""

    def __init__(self, test=hybrid):
        self.test = test

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        if reuse is not None:
            raise ValueError("integration study cannot reuse saved systems")
        return _System(
            wires, sampling, frequency_hz, conditions=conditions, retain=retain, test=self.test
        )
