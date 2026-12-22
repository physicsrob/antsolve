"""Sparse support is identical to testing the whole local current matrix."""

import unittest

import torch

from antsolve import Model, Wire
from antsolve.kernels import Plan
from antsolve.solvers.sinusoidal import open_trial, restrict


class CurrentSupport(unittest.TestCase):
    def test_branch_basis_and_zero_slope_variations(self):
        origin = (0.0, 0.0, 0.0)
        ends = ((0.0, 0.0, 0.5), (0.0, 0.5, 0.0), (0.0, -0.5, 0.0))
        wires = tuple(Wire(i, 64, origin, p, 0.001) for i, p in enumerate(ends, 1))
        plan = Plan(Model(wires, ((1, 1, 1.0),), 300))
        r = plan.radius.detach().clone().requires_grad_()
        trial = open_trial(plan, plan.geometry(radii=r))
        generator = torch.Generator().manual_seed(847)
        h = torch.randn(3 * plan.n, 19, generator=generator, dtype=trial.dtype, requires_grad=True)
        for a in (h, h.conj()):
            actual = restrict(plan, trial, a)
            direct = trial.flatten(0, 1).mH @ a
            torch.testing.assert_close(actual, direct, rtol=1e-13, atol=1e-11)
            seed = torch.randn(actual.shape, generator=generator, dtype=trial.dtype)

            def grad(v):
                return torch.autograd.grad(v, (r, h), seed, retain_graph=True)

            torch.testing.assert_close(grad(actual), grad(direct), rtol=1e-10, atol=1e-8)
