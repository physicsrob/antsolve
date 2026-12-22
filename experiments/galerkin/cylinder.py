"""Research-only rooftop Galerkin controls for straight parallel wires. See cylinder.md."""

import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import torch

from antsolve.kernels import NEC2, Geometry, Plan

K = NEC2.two_pi


@dataclass(frozen=True)
class Solution:
    matrix: torch.Tensor  # (joint, joint), ohms
    rhs: torch.Tensor  # (joint,), V
    coeff: torch.Tensor  # (joint,), peak A along the first segment's axis
    endpoints: torch.Tensor  # (segment, start/end), peak A along each local axis
    feed_current: torch.Tensor  # scalar, peak A referred to a 1 V drive

    @property
    def mean(self):
        return self.endpoints.mean(-1)


@lru_cache(maxsize=16)
def _gauss(order, device):
    x, w = np.polynomial.legendre.leggauss(order)
    return torch.as_tensor(0.5 * (x + 1), device=device), torch.as_tensor(0.5 * w, device=device)


def _near(z, a, order):
    # Remove 1/R analytically. Its mean is a complete elliptic integral evaluated
    # using the arithmetic-geometric mean with the complementary modulus.
    length = torch.sqrt(z.square() + 4 * a.square())
    x, y = torch.ones_like(z), z.abs() / length
    for _ in range(10):
        x, y = (x + y) * 0.5, torch.sqrt(x * y)
    static = 1 / (length * x)

    t, w = _gauss(2 * order, z.device)
    chord = 2 * a * torch.sin((math.pi / 2) * t.square())
    r = torch.sqrt(z[:, None].square() + chord.square())
    regular = torch.complex(-2 * torch.sin(0.5 * K * r).square(), -torch.sin(K * r)) / r
    return static + (regular * (2 * t * w)).sum(-1)


def _green(z, d, a, kernel, order):
    """Azimuthal mean of exp(-jkR)/R, omitting the common 1/(4π)."""
    if kernel == "reduced":
        return _helmholtz(z.square() + d.square() + a.square())

    out = torch.empty_like(z, dtype=torch.complex128)
    coaxial = d == 0
    near = coaxial & (z.abs() < 2 * a)
    if near.any():
        out[near] = _near(z[near], a, order)

    far = coaxial & ~near
    if far.any():
        n = order // 2 + 2
        phi = _angles(n, z.device)
        chord = 2 * a * torch.sin(0.5 * phi)
        out[far] = _helmholtz(z[far, None].square() + chord.square()).mean(-1)

    # For separated axes average over the length and orientation of the chord
    # between independent points on the two cross sections. Distant pairs
    # resolve with fewer angular samples per dimension.
    if not coaxial.all():
        sep = torch.sqrt(z.square() + d.square())
        ratio = (sep / a).clamp_min(4)
        for lo, hi in ((4, 8), (8, 16), (16, 64), (64, 256), (256, math.inf)):
            (choose,) = torch.where(~coaxial & (ratio >= lo) & (ratio < hi))
            if not len(choose):
                continue
            n = math.ceil((order + 2) / math.log(lo / 2))
            phi = _angles(n, z.device)
            chord = 2 * a * torch.sin(0.5 * phi)
            cross = 2 * chord[:, None] * torch.cos(phi)
            for idx in choose.split(max(1, 524288 // (n * n))):
                r2 = sep[idx, None, None].square() + chord[:, None].square()
                out[idx] = _helmholtz(r2 + d[idx, None, None] * cross).mean((-1, -2))
    return out


def _helmholtz(r2):
    r = torch.sqrt(r2)
    return torch.complex(torch.cos(K * r), -torch.sin(K * r)) / r


@lru_cache(maxsize=16)
def _angles(n, device):
    return (math.pi / n) * (torch.arange(n, device=device, dtype=torch.float64) + 0.5)


def _panels(center, width, d, a, kernel, order):
    """Integrate each piece from the nearest point to zero out to either end."""
    # When the zero falls exactly on an edge, keep the full interval as a
    # single piece. Differentiating a clamped split there would lose the
    # boundary contribution of the discarded zero-width half.
    inside = center.abs() < width / 2
    near = torch.where(inside, 0.5 - center / width, (center < 0).to(center.dtype))
    delta = width.new_tensor([0, 1]) - near[:, None]
    row, side = torch.where(delta != 0)
    step = delta[row, side]
    z0 = torch.where(inside, 0.0, center - torch.sign(center) * width / 2)
    scale = torch.maximum(z0.abs(), d / 2)
    if kernel == "tube":
        scale = torch.where(scale == 0, a / 8, scale)
    else:
        scale = scale.clamp_min(a / 2)
    # Dyadic bands have a bounded ratio of outer to inner distance. Only
    # the innermost band on a common axis can see a logarithmic singularity.
    ratio = step.abs() * width[row] / scale[row]
    counts = 1 + torch.ceil(torch.log2(ratio)).clamp_min(0).long()
    part = torch.repeat_interleave(torch.arange(len(row), device=row.device), counts)
    index = torch.arange(len(part), device=row.device)
    exponent = index + 1 - counts.cumsum(0)[part]
    first = exponent == 1 - counts[part]
    hi = torch.exp2(exponent.to(width.dtype))
    lo = torch.where(first, 0, hi / 2)
    row = row[part]
    step = step[part]
    t, w = _gauss(order, width.device)
    graded = first & (d[row] == 0) & (z0[row] == 0) & (kernel == "tube")
    local = torch.where(graded[:, None], t**8, t)
    weight = torch.where(graded[:, None], 8 * t**7 * w, w)
    dt = step[:, None] * (lo[:, None] + (hi - lo)[:, None] * local)
    # Compute the axial separation from the near endpoint directly. A
    # subtraction of two segment-scale numbers loses the smallest nodes.
    z = z0[row, None] + width[row, None] * dt
    rel = near[row, None] + dt
    jac = width[row] * step.abs() * (hi - lo)
    return row, z, rel, jac[:, None] * weight


def _pairs(h1, h2, axial, d, a, kernel, order):
    """Double integral for pairs oriented along a common positive axis."""
    # In z = s_i - s_j the convolution has rising, flat and falling pieces.
    short, long = torch.minimum(h1, h2), torch.maximum(h1, h2)
    widths = torch.stack((short, long - short, short), dim=1)
    pair, piece = torch.where(widths > 0)
    center = axial[pair] + (piece - 1) * long[pair] / 2
    width = widths[pair, piece]
    # For unequal touching intervals, cancellation in the subtraction above
    # must not turn the common endpoint into a very small gap.
    touching = ((d == 0) & (axial.abs() == (h1 + h2) / 2))[pair]
    inner = touching & ((piece - 1) == -torch.sign(axial[pair]))
    center = torch.where(inner, torch.sign(axial[pair]) * width / 2, center)
    row, z, t, weight = _panels(center, width, d[pair], a, kernel, order)
    i = pair[row]
    distance = d[i, None].expand_as(z).reshape(-1)
    green = _green(z.reshape(-1), distance, a, kernel, order).reshape_as(z)
    f = piece[row, None]
    u, v = h1[i, None], h2[i, None]
    # Length and midpoint of the overlap, then its exact second moment.
    overlap = short[i, None] * torch.where(f == 0, t, torch.where(f == 2, 1 - t, 1.0))
    x = (t - 0.5) * width[row, None]
    a0 = torch.where(u > v, x / u, 0.0) + 0.5
    b0 = torch.where(v > u, -x / v, 0.0) + 0.5
    r = torch.where(f == 1, a0, torch.where(f == 0, overlap / (2 * u), 1 - overlap / (2 * u)))
    s = torch.where(f == 1, b0, torch.where(f == 2, overlap / (2 * v), 1 - overlap / (2 * v)))
    product = r * s + overlap.square() / (12 * u * v)
    shapes = torch.stack((1 - r - s + product, s - product, r - product, product), dim=-1)
    slopes = z.new_tensor([1, -1, -1, 1]) / (u * v)[..., None]
    integrand = (K**2 * shapes - slopes) * (weight * overlap * green)[..., None]
    out = green.new_zeros((len(h1), 4)).index_add(0, i, integrand.sum(1))
    return (1j * NEC2.eta / (4 * math.pi * K)) * out.reshape(-1, 2, 2)


def _sign(g):
    return torch.sign(g.direction @ g.direction[0])


def blocks(g: Geometry, *, kernel="tube", order=16):
    """Return [segment, segment, endpoint, endpoint] local-axis reaction blocks, Ω."""
    if kernel not in ("tube", "reduced") or not isinstance(order, int) or order < 4:
        raise ValueError("expected tube or reduced with quadrature order >= 4")
    if g.length.ndim != 1 or g.length.numel() == 0 or g.length.dtype != torch.float64:
        raise ValueError("expected one float64 geometry")
    if not all(torch.isfinite(x).all() for x in (g.center, g.direction, g.length, g.radius)):
        raise ValueError("expected finite coordinates and dimensions")
    axis = g.direction[0]
    sign = _sign(g)
    if not torch.allclose(g.direction, sign[:, None] * axis, atol=1e-12, rtol=0):
        raise ValueError("the cylinder controls require parallel segments")
    a = g.radius.mean()
    if a <= 0 or (g.length <= 0).any() or not torch.allclose(g.radius, a, rtol=1e-12, atol=0):
        raise ValueError("expected positive lengths and a uniform positive radius")
    n = len(g.length)
    i, j = torch.triu_indices(n, n, device=axis.device)
    diff = g.center[i] - g.center[j]
    axial = diff @ axis
    distance = torch.linalg.vector_norm(diff - axial[:, None] * axis, dim=1)
    tol = 128 * torch.finfo(g.length.dtype).eps * g.center.abs().max().clamp_min(1)
    coaxial = distance <= tol
    if ((~coaxial) & (distance < 4 * a * (1 - 1e-13))).any():
        raise ValueError("separate the parallel axes by at least four radii")
    distance = torch.where(coaxial, 0.0, distance)
    h1, h2 = g.length[i], g.length[j]
    half = (h1 + h2) / 2
    gap = axial.abs() - half
    if ((i != j) & coaxial & (gap < -tol)).any():
        raise ValueError("overlapping coaxial segments")
    axial = torch.where(coaxial & (gap.abs() <= tol), torch.sign(axial) * half, axial)
    # Bound scratch storage for the angular quadrature.
    args = (h1, h2, axial, distance)
    chunks = zip(*(x.split(1024) for x in args))
    z = torch.cat([_pairs(*part, a, kernel, order) for part in chunks])
    z = torch.where((sign[i] < 0)[:, None, None], -z.flip(1), z)
    z = torch.where((sign[j] < 0)[:, None, None], -z.flip(2), z)
    z = torch.where((i == j)[:, None, None], (z + z.mT) / 2, z)
    result = z.new_empty((n, n, 2, 2))
    result[i, j] = z
    result[j, i] = z.mT
    return result


def _projection(plan, g):
    """Map one unknown per connection to start/end currents, with both free tips zero."""
    nodes = torch.full((plan.n, 2), -1, device=g.length.device, dtype=torch.long)
    count = 0
    for j, side, other in plan.conn:
        unique = plan.idx < j
        i, k = plan.idx[unique], j[unique]
        left, right = (side[unique] > 0).long(), (other[unique] > 0).long()
        if (nodes[i, left] >= 0).any() or (nodes[k, right] >= 0).any():
            raise ValueError("branches are outside the straight-wire model")
        ids = torch.arange(count, count + len(i), device=g.length.device)
        nodes[i, left] = ids
        nodes[k, right] = ids
        count += len(i)
    if (nodes == -1).all(1).any():
        raise ValueError("each wire needs at least two segments for a rooftop current")
    mask = nodes[:, :, None] == torch.arange(count, device=g.length.device)
    return (mask * _sign(g)[:, None, None]).reshape(-1, count).to(torch.complex128)


def solve(plan: Plan, g: Geometry, *, kernel="tube", order=16):
    """Solve a free-space, unloaded 1 V wire experiment with piecewise constant drive."""
    if plan.ground != -1 or plan.m.loads or plan.ek or plan.profile != NEC2:
        raise ValueError("expected unloaded free space with the NEC-2 profile and no EK")
    if (
        not torch.isfinite(plan.voltage).all()
        or (plan.voltage.imag != 0).any()
        or (plan.voltage.real < 0).any()
        or abs(plan.voltage.sum() - 1) > 1e-12
    ):
        raise ValueError("expected a real positive 1 V total drive")
    z = blocks(g, kernel=kernel, order=order)
    b = _projection(plan, g)
    matrix = b.T @ z.permute(0, 2, 1, 3).reshape(2 * plan.n, -1) @ b
    rhs = b.T @ plan.voltage.repeat_interleave(2) / 2
    coeff = torch.linalg.solve(matrix, rhs)
    endpoints = (b @ coeff).reshape(-1, 2)
    return Solution(matrix, rhs, coeff, endpoints, torch.vdot(rhs, coeff))
