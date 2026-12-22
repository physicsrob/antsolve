"""Independent free-space rooftop Galerkin control. See rooftop.md."""

from dataclasses import dataclass
from math import pi

import numpy as np
import torch

from antsolve.kernels import NEC2, Geometry, Plan

_K = NEC2.two_pi


@dataclass(frozen=True)
class Solution:
    matrix: torch.Tensor
    rhs: torch.Tensor
    coeff: torch.Tensor
    endpoints: torch.Tensor
    feed_current: torch.Tensor

    @property
    def mean(self):
        """Segment average (also midpoint) of each linear local current in A."""
        return self.endpoints.mean(-1)


def _check_model(plan):
    if plan.ground != -1 or plan.m.ge == 1 or plan.m.loads:
        raise ValueError("expected unloaded wires in free space")


def projection(plan: Plan) -> torch.Tensor:
    """Map joint currents to local start/end currents ordered by segment."""
    _check_model(plan)
    i = plan.idx
    links = []
    for j, side, other in plan.conn:
        # Each joint is listed in both directions. Its lower-index segment
        # defines the positive current. Equal ends need opposite local signs.
        pair = torch.stack((2 * i + (side == 1), 2 * j + (other == 1), -side * other), -1)
        links.append(pair[i < j])
    if not links:
        return plan.voltage.new_zeros((2 * plan.n, 0))
    pairs = torch.cat(links)
    first, second, sign = pairs[pairs[:, 0].argsort()].unbind(-1)
    if torch.unique(torch.cat((first, second))).numel() != 2 * len(first):
        raise ValueError("rooftop control requires joints of degree two")
    result = plan.voltage.new_zeros((2 * plan.n, len(first)))
    columns = torch.arange(len(first), device=i.device)
    result[first, columns] = 1.0
    result[second, columns] = sign.to(result.dtype)
    return result


def _dot(x, y):
    return (x * y).sum(-1)


def _shapes(t):
    """Endpoint shape functions at a fractional displacement from center."""
    return torch.stack((0.5 - t, 0.5 + t), -1)


def _far(delta, obs, src, radius, x, w):
    """Affine tensor rule. obs and src are full directed segment vectors."""
    # Expand R² around the midpoint difference only for well-separated spans.
    s = x[None, :, None]
    t = x[None, None, :]
    r2 = (
        (_dot(delta, delta) + radius.square())[:, None, None]
        + 2 * s * _dot(delta, obs)[:, None, None]
        - 2 * t * _dot(delta, src)[:, None, None]
        + s.square() * _dot(obs, obs)[:, None, None]
        + t.square() * _dot(src, src)[:, None, None]
        - 2 * s * t * _dot(obs, src)[:, None, None]
    )
    r = r2.sqrt()
    weighted = (_shapes(x) * w[:, None]).to(torch.complex128)
    return weighted.T @ (torch.exp(-1j * _K * r) / r) @ weighted


def _coordinates(delta, tangent, radius):
    """Axial position and softened distance from a source centerline."""
    z = _dot(delta, tangent)
    perp = delta - z[..., None] * tangent
    return z, (_dot(perp, perp) + radius.square()).sqrt()


@torch.no_grad()
def _panels(delta, obs, tangent, length, radius):
    """Bisect the observer at shrinking distances from endpoints and bends."""
    ids = torch.arange(len(length), device=length.device)
    center = torch.zeros_like(length)
    width = torch.ones_like(length)
    transverse = torch.linalg.cross(obs, tangent).norm(dim=-1)
    size = obs.norm(dim=-1)
    panels = []
    while ids.numel():
        z, rho = _coordinates(delta[ids] + center[:, None] * obs[ids], tangent[ids], radius)
        end_distance = torch.hypot(z.abs() - length[ids] / 2, rho)
        # The first criterion resolves peaks near the source ends. The second
        # resolves close approaches to its interior and vanishes for parallels.
        split = (width * size[ids] > end_distance) | (width * transverse[ids] > rho)
        panels.append((ids[~split], center[~split], width[~split]))
        ids = ids[split].repeat(2)
        half = width[split] / 2
        center = center[split].repeat(2) + 0.5 * torch.cat((-half, half))
        width = half.repeat(2)
    return (torch.cat(parts) for parts in zip(*panels))


def _near(delta, obs, tangent, length, radius, x, w):
    """Integrate the source in sinh coordinates for each observer quadrature node."""
    pairs, center, width = _panels(delta, obs, tangent, length, radius)
    s = (center[:, None] + width[:, None] * x).flatten()
    weight = (width[:, None] * w).flatten()
    pairs = pairs.repeat_interleave(len(x))
    z, rho = _coordinates(delta[pairs] + s[:, None] * obs[pairs], tangent[pairs], radius)
    h = length[pairs]
    # y = z + rho sinh(u), R = rho cosh(u), so dy/R = du. The source
    # integration measure here is d(y/h)/R, hence the final factor 1/h.
    left = torch.asinh((-h / 2 - z) / rho)
    right = torch.asinh((h / 2 - z) / rho)
    count = torch.ceil((right - left) / 1.25).long().clamp_min(1)
    du = (right - left) / count
    nodes = torch.arange(len(s), device=s.device).repeat_interleave(count)
    local = torch.arange(len(nodes), device=s.device) - (count.cumsum(0) - count)[nodes]
    u = left[nodes, None] + du[nodes, None] * (local[:, None] + 0.5 + x)
    r = rho[nodes, None] * u.cosh()
    t = (z[nodes, None] + rho[nodes, None] * u.sinh()) / h[nodes, None]
    phase = torch.exp(-1j * _K * r) * w
    src = (phase[..., None] * _shapes(t)).sum(1)
    outer = (_shapes(s) * (weight * du / h)[:, None])[nodes]
    blocks = outer[:, :, None] * src[:, None, :]
    return blocks.new_zeros((len(length), 2, 2)).index_add(0, pairs[nodes], blocks)


def segment_blocks(plan: Plan, g: Geometry, *, order=12) -> torch.Tensor:
    """Return local reactions [observer, source, test end, trial end] in ohms."""
    _check_model(plan)
    if (
        g.wavelength.ndim
        or g.length.shape != (plan.n,)
        or g.radius.shape != (plan.n,)
        or g.center.shape != (plan.n, 3)
        or g.direction.shape != (plan.n, 3)
    ):
        raise ValueError("expected an unbatched geometry at one frequency")
    if not plan.n or not (g.radius == g.radius[0]).all() or not 0 < g.radius[0] < float("inf"):
        raise ValueError("the reduced kernel requires one positive uniform radius")
    x, w = (plan.alg.arr(a / 2) for a in np.polynomial.legendre.leggauss(order))
    radius = g.radius[0]
    # Integrate each unordered pair once, transforming the longer span as
    # source so that a short observer cannot miss its peak.
    i, j = torch.triu_indices(plan.n, plan.n, device=g.length.device)
    swap = g.length[i] > g.length[j]
    i, j = torch.where(swap, j, i), torch.where(swap, i, j)
    delta = g.center[i] - g.center[j]
    spans = g.direction * g.length[:, None]
    close = delta.norm(dim=-1) <= 2 * g.length[j]
    moments = plan.voltage.new_zeros((len(i), 2, 2))
    # Bound temporary storage separately for graded and affine quadrature.
    for p in torch.where(close)[0].split(96):
        if p.numel():
            moments[p] = _near(
                delta[p], spans[i[p]], g.direction[j[p]], g.length[j[p]], radius, x, w
            )
    for p in torch.where(~close)[0].split(max(1, 262144 // order**2)):
        if p.numel():
            moments[p] = _far(delta[p], spans[i[p]], spans[j[p]], radius, x, w)
    # Linear endpoint shapes sum to one. Sum the four moments for the
    # constant derivative term. h_i h_j cancels the two factors 1/h.
    vector = (_K**2 * _dot(spans[i], spans[j]))[:, None, None] * moments
    signs = g.length.new_tensor([[1, -1], [-1, 1]])
    scalar = signs * moments.sum((-2, -1), keepdim=True)
    pair = (1j * NEC2.eta / (4 * pi * _K)) * (vector - scalar)
    # Reciprocity uses a transpose, including the local endpoint indices.
    same = (i == j)[:, None, None]
    pair = torch.where(same, (pair + pair.mT) / 2, pair)
    blocks = pair.new_empty((plan.n, plan.n, 2, 2))
    blocks[i, j] = pair
    blocks[j, i] = pair.mT
    return blocks


def operator(plan: Plan, g: Geometry, *, order=12):
    """Return the joint-to-endpoint projection and the undriven operator in ohms."""
    p = projection(plan)
    if not p.shape[1] or not p.reshape(plan.n, 2, -1).any(dim=(1, 2)).all():
        raise ValueError("each segment needs at least one interior joint")
    blocks = segment_blocks(plan, g, order=order)
    matrix = p.T @ blocks.transpose(1, 2).reshape(2 * plan.n, 2 * plan.n) @ p
    return p, matrix


def solve(plan: Plan, g: Geometry, *, order=12) -> Solution:
    """Solve for joint currents. Use a 1 V drive profile for feed_current in A."""
    p, matrix = operator(plan, g, order=order)
    rhs = p.T @ (plan.voltage.repeat_interleave(2) / 2)
    coeff = torch.linalg.solve(matrix, rhs)
    endpoints = (p @ coeff).reshape(plan.n, 2)
    feed_current = torch.vdot(plan.voltage, endpoints.mean(-1))
    return Solution(matrix, rhs, coeff, endpoints, feed_current)
