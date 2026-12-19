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


def sinc_minus_one(phase):
    """Compute sin(x)/x − 1 with accurate values and derivatives near zero."""
    x = phase.square()
    series = x * (-1 / 6 + x * (1 / 120 + x * (-1 / 5040 + x * (1 / 362880 - x / 39916800))))
    small = phase.abs() < 0.1
    return torch.where(small, series, torch.sinc(torch.where(small, 1.0, phase) / pi) - 1)


def means(g, trial):
    """Integrate the constant impressed field analytically on each segment."""
    return trial[:, 0] + trial[:, 2] * sinc_minus_one(K * g.length[:, None] / 2)


def restrict(plan, trial, fields):
    """Apply the adjoint of the three-piece current map to many columns.

    Each basis has support on its central interval and each immediate
    neighbor. Read support from the fixed topology, including coefficients
    that vanish at one geometry but have a nonzero derivative there.
    For small arrays and large branch points a dense product is cheaper.
    """
    n = plan.n
    if n < 192 or len(plan.conn) > 3 or plan._repeated:
        return trial.flatten(0, 1).mH @ fields
    central = plan.idx
    rows = torch.stack([central, *(j for j, _, _ in plan.conn)], -1)
    weights = trial[rows, :, central[:, None]]
    # Padded entries and reflected end conditions refer to the central
    # interval itself. The first column already includes all its terms.
    mask = rows != central[:, None]
    mask[:, 0] = True
    weights = (weights * mask[..., None]).flatten(1).unsqueeze(1)
    panels = fields.reshape(n, 3, -1)[rows].flatten(1, 2)
    return torch.bmm(weights.conj(), panels).squeeze(1)


def pieces(plan, g):
    """Compact sinusoidal splines with zero current at each free rim.

    On the center piece set I(0)=1. On every adjoining piece the continuation
    has zero value and slope at the far end. Its near-end current is therefore
    its signed slope (in radians) times tan(h), h the electrical half-length.
    Kirchhoff's law then gives I + L dI/dn = 0 at each end of the center
    piece. The ratio of the wire factors carries the radius change through
    a junction. A reflected end instead has zero outward slope.
    """
    h = (K / 2) * g.length
    s, c = h.sin(), h.cos()
    cm = 2 * (h / 2).sin().square()
    inv = -torch.log((K / 2) * g.radius) - 0.577215664
    links = []
    for side in (-1, 1):
        adj = torch.zeros_like(h)
        reflected = torch.zeros_like(h, dtype=torch.bool)
        for j, end, _ in plan.conn:
            adj = adj + (end == side) * (s[j] / c[j]) * (inv / inv[j])
            reflected = reflected | ((end == side) & (j == plan.idx))
        links.append(
            (
                torch.where(reflected, c, s + adj * c),
                torch.where(reflected, s, cm + adj * s),
                (~reflected).to(h.dtype),
            )
        )
    (ul, vl, left), (ur, vr, right) = links
    determinant = ul * vr + ur * vl
    b, d = (vr * left - vl * right) / determinant, (ur * left + ul * right) / determinant
    # Scatter one central piece and one continuation per incident branch.
    rows = torch.stack((torch.ones_like(h), b, d), -1)
    yield plan.idx, rows
    for j, side, other in plan.conn:
        slope = b * c - side * d * s
        factor = torch.where(
            (side != 0) & (j != plan.idx), other * slope * inv / (2 * inv[j] * s[j] * c[j]), 0.0
        )
        value = torch.stack((cm[j], other * s[j], -c[j]), -1) * factor[:, None]
        yield j, value


def open_trial(plan, g):
    """Dense (interval, local function, basis) map from the compact splines."""
    support = pieces(plan, g)
    _, rows = next(support)
    out = torch.diag_embed(rows.mT).movedim(0, -1)
    for j, value in support:
        out = out.index_put((j, plan.idx), value, accumulate=True)
    return out.transpose(1, 2).to(torch.complex128)
