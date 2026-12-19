"""Galerkin tests and quadrature for sinusoidal wire currents."""

from functools import lru_cache
from math import ceil, pi

import numpy as np
import torch

from ..kernels import NEC2

K = NEC2.two_pi


@lru_cache(maxsize=32)
def _legendre(order):
    # Cache quadrature values only. A tensor created during an inference-only
    # mesh search cannot be saved for backward on a later design step.
    return np.polynomial.legendre.leggauss(order)


def _rule(order, device):
    x, w = _legendre(order)
    return torch.as_tensor(x, device=device), torch.as_tensor(w, device=device)


def _trial(plan, g):
    # Each column is a full NEC trial function. Normalize at its own center
    # so the expansion coefficients are in amperes and the tests are O(1).
    eye = torch.eye(plan.n, dtype=g.center.dtype, device=g.center.device)
    a, b, c = plan.currents(g, plan.basis(g), eye / g.wavelength)
    peak = (a + c).diagonal()
    return (torch.stack((a + c, b, c), -1).permute(1, 2, 0) / peak).to(torch.complex128)


def _grading(g):
    """Transformed half-lengths and the common number of panels per half."""
    upper = torch.asinh(0.5 * g.length[:, None] / g.radius[:, None])
    return upper, ceil(upper.detach().max().item() / 2.4)


def _observation(g, order):
    """End-graded nodes for incident fields and wire tests of patch fields."""
    x, w = _rule(order, g.center.device)
    h = 0.5 * g.length[:, None]
    radius = g.radius[:, None]
    upper, panels = _grading(g)
    v = (x + 1 + 2 * torch.arange(panels, device=x.device)[:, None]).flatten()
    v = v * upper / (2 * panels)
    s = h - radius * torch.sinh(v)
    weight = w.repeat(panels) * upper / (2 * panels) * radius * torch.cosh(v)
    return torch.cat((-s, s), 1), torch.cat((weight, weight), 1)


def _weighted_tests(s, weights, k=K):
    """Weight the local wire functions 1, sin(ks), cos(ks) − 1 at each point."""
    phase = k * s
    functions = torch.stack((torch.ones_like(s), phase.sin(), -2 * (phase / 2).sin().square()), -1)
    return weights[..., None] * functions


def means(g, trial):
    """Integrate the constant impressed field analytically on each segment."""
    return trial[:, 0] + trial[:, 2] * (torch.sinc(K * g.length[:, None] / (2 * pi)) - 1)
