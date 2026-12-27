"""Ordered receiver intervals for wire corrections, in wavelengths."""

from typing import NamedTuple

import torch

from ..sinusoidal import K, _rule


class Pair(NamedTuple):
    """Source index j identifies the original wire segment for reflection."""

    delta: torch.Tensor
    u: torch.Tensor
    v: torch.Tensor
    S: torch.Tensor
    T: torch.Tensor
    a: torch.Tensor
    j: torch.Tensor

    def select(self, indices):
        return Pair(*(x[indices] for x in self))

    def distinct_images(self):
        """First row of each distinct geometry, and the index that restores every row.

        Only the values of a detached pair may be shared this way: the rows
        of translated copies still move independently.
        """
        keys = torch.column_stack(self[:-1])
        unique, restore = torch.unique(keys, dim=0, return_inverse=True)
        ids = torch.arange(len(keys), device=keys.device)
        first = ids.new_full((len(unique),), len(ids)).scatter_reduce_(0, restore, ids, "amin")
        return first, restore


def pairs(g, index, *, image=False):
    i, j = index // len(g.length), index % len(g.length)
    center, v = g.center[j], g.direction[j]
    if image:
        flip = g.center.new_tensor([1.0, 1.0, -1.0])
        center, v = center * flip, v * flip
    return Pair(
        g.center[i] - center, g.direction[i], v, g.length[i] / 2, g.length[j] / 2, g.radius[i], j
    )


def roots(a, b, c, S):
    """Active roots of a*s**2 + 2*b*s + c, padded with the right edge.

    The c/q branch also handles the finite root of a linear equation.
    A tangent has zero measure and contributes no switch.
    """
    disc = b.square() - a * c
    active = disc > 0
    q = -b - torch.copysign(torch.sqrt(torch.where(active, disc, 1.0)), b)

    def one(num, den):
        within = active & (num.abs() < den.abs() * S)
        return torch.where(within, num / torch.where(within, den, 1.0), S)

    return one(q, a), one(c, q)


def intersections(delta, u, gap, S):
    """Roots for |delta+s*u|**2 = gap, including non-unit projected tangents."""
    return roots(u.square().sum(-1), (delta * u).sum(-1), delta.square().sum(-1) - gap, S)


def clipped(pair, cutoff):
    """Split each affected pair into the part inside KH and its complement.

    The cutoff depends on distance to the source *center*. Only the receiver
    can be cut. All new endpoints and weights stay in the derivative graph.
    """
    d, u, _, S, _, a, _ = pair
    center = -(d * u).sum(-1)
    transverse = d + center[:, None] * u
    gap = cutoff * cutoff - a.square() - transverse.square().sum(-1)
    active = gap > 0
    width = torch.sqrt(torch.where(active, gap, 1.0))
    lo = torch.where(active, torch.clamp(center - width, -S, S), S)
    hi = torch.where(active, torch.clamp(center + width, -S, S), S)
    return lo, hi


def panels(pair, *, cuts=(), center=False, norton=False):
    """Grade the receiver for projected tips and closest approach on each piece.

    Detach only the decisions. Cut locations can move through the interval.
    """
    ratio = 0.45
    delta, u, v, S, T, a, _ = pair
    if cuts:
        boundary = torch.column_stack((-S, *cuts, S)).sort(1).values
        keep = boundary[:, 1:] > boundary[:, :-1]
        first, j = keep.nonzero(as_tuple=True)
        left, right = boundary[first, j], boundary[first, j + 1]
        mid, half = (left + right) / 2, (right - left) / 2
    else:
        first = torch.arange(len(S), device=S.device)
        mid, half = S.new_zeros(len(S)), S
    d, u, v, T, a = (x.detach() for x in (delta, u, v, T, a))
    angle = (u - (u * v).sum(-1, keepdim=True) * v).square().sum(-1)
    work = []
    while len(first):
        i = first
        distance = d[i] + mid.detach()[:, None] * u[i]
        width = half.detach().square()
        split = width > (1.0 / K) ** 2
        z = (distance * v[i]).sum(-1)
        rho2 = (distance - z[:, None] * v[i]).square().sum(-1)
        normal = rho2 + a[i].square()
        tip = normal + (z.abs() - T[i]).square()
        split = split | (width > ratio**2 * tip) | (width * angle[i] > ratio**2 * normal)
        if center:
            radial2 = distance.square().sum(-1) + a[i].square()
            split = split | (width > ratio**2 * radial2)
        if norton:
            # The azimuthal basis of the shifted Norton ray can rotate on
            # the scale of a wire radius even far above the image.
            xy = distance[:, :2].square().sum(-1) + a[i].square()
            speed = u[i, :2].square().sum(-1)
            far = distance.square().sum(-1) > 0.95
            split = split | (far & (width * speed > ratio**2 * xy))
            # The unit normal of the radius shift turns on the scale of the
            # bare distance to the source axis, which the radius would hide,
            # until the kernel's aligned fallback at 1e-10.
            split = split | (width * angle[i] > ratio**2 * rho2.clamp_min(1e-10))
        work.append((i[~split], mid[~split], half[~split]))
        first, m, h = i[split], mid[split], half[split] / 2
        if (m + h == m).any():
            raise ArithmeticError("wire correction panel below floating-point resolution")
        first, mid, half = first.repeat(2), torch.cat((m - h, m + h)), h.repeat(2)
    return tuple(torch.cat(x) for x in zip(*work, strict=True))


def points(pair, order, **kwargs):
    """Return one owner, position and physical weight for each quadrature node."""
    i, mid, half = panels(pair, **kwargs)
    x, w = _rule(order, pair.S.device)
    return (
        i.repeat_interleave(order),
        (mid[:, None] + half[:, None] * x).flatten(),
        (half[:, None] * w).flatten(),
    )
