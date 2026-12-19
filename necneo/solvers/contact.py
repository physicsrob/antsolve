"""Electric testing of a wire contact and its spreading surface current."""

from math import ceil, pi

import torch

from ..kernels import NEC2
from . import sinusoidal


def _square(d, radius, order):
    """Four triangles with their common vertex at the wire attachment."""
    x, w = sinusoidal._rule(order, d.device)
    normals = d.new_tensor([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
    rays = normals[:, None] + x[None, :, None] * normals.roll(-1, 0)[:, None]
    rays = rays.flatten(0, 1)
    normals = normals.repeat_interleave(order, 0)
    upper = torch.asinh(2 * d / radius)
    panels = ceil(upper.detach().item() / 2.4)
    v = (
        (x + 1 + 2 * torch.arange(panels, device=x.device)[:, None]).flatten()
        * upper
        / (2 * panels)
    )
    t = radius * torch.sinh(v)
    dt = radius * torch.cosh(v) * w.repeat(panels) * upper / (2 * panels)
    xy = (t[:, None, None] * rays).flatten(0, 1)
    area = ((t * dt)[:, None] * w.repeat(4)).flatten()
    return xy, area, 2 * d * rays, 2 * d * w.repeat(4), normals


def _currents(d, xy, project):
    """Project the eight bilinear currents and one signed radial current."""
    signs = d.new_tensor([[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]])
    shape = 1 + xy[:, None] * signs / d
    regular = (shape.prod(-1)[..., None] * project[:, None] / 4).flatten(1)
    gradient = (signs * shape.flip(-1) / (4 * d)).flatten(1)
    radial = xy * ((2 / xy.square().sum(1) - 1 / d.square()) / (4 * pi))[:, None]
    return torch.cat((regular, (radial * project).sum(1, keepdim=True)), 1), gradient


def project(plan, g, p, i, side, first, receiver, points, *, order=12):
    """Regularized PCINT by integration by parts on the parent square.

    The divergence of the radial basis contains a unit point charge at the
    junction. Resolve that term with the same scalar Green function as the
    wire endpoint, even when a receiver lies inside a quadrature cell.
    """
    d = p.area[first].sqrt() / 2
    frame = p.tangent[first]
    end = g.center[i] + side * g.length[i] * g.direction[i] / 2
    tangent = g.direction[receiver]
    radius = g.radius[receiver]
    k = plan.profile.two_pi

    def potential(xy):
        delta = points[:, None] - (end + xy @ frame)
        r = (delta.square().sum(-1) + radius.square()).sqrt()
        green = torch.exp(-1j * k * r) / r
        gradient = -(1 + 1j * k * r) * green / r.square() * (delta * tangent).sum(-1)
        return green, gradient

    xy, area, edge, length, normal = _square(d, radius, order)
    # div(F) = delta(0) − 1/(2πd²). The surface and edge terms
    # remain smooth with the receiving wire radius in the Green distance.
    j, derivative = _currents(d, xy, (frame @ tangent)[None])
    div = torch.cat((derivative, (-1 / (2 * pi * d.square())).expand(len(xy), 1)), 1)
    green, gradient = potential(xy)
    values = (k * k * green * area) @ j.to(green.dtype) + (gradient * area) @ div.to(green.dtype)
    flux, _ = _currents(d, edge, normal)
    values = values - (potential(edge)[1] * length) @ flux.to(green.dtype)
    factor = -1j * plan.profile.eta / (4 * pi * k)
    regular = factor * values[:, :8].reshape(-1, 4, 2)
    point = potential(d.new_zeros((1, 2)))[1][:, 0]
    return regular, factor * (values[:, 8] + point)


def _spread(x):
    """Unit outward sheet current around a wire normal to the plane."""
    return x / (2 * pi * x.square().sum(-1, keepdim=True))


def regions(p, joined):
    """Map connected rectangular neighbours of the split face.

    Propagate across shared edges, never across an air gap to a separate
    sheet. Only the source grid controls membership. A displaced receiver
    or a change of frequency cannot introduce another surface basis.
    """
    if not joined or not p.aspect:
        return
    aspect = p.area.new_tensor([a or 0 for a in p.aspect])
    width = (p.area * aspect).sqrt()
    height = p.area / torch.where(width > 0, width, 1.0)
    sides = torch.stack((width, height), -1)
    mask = aspect > 0
    for _, _, first in joined:
        mask[first - 1 : first + 3] = False
    if not mask.any():
        return
    for column, (_, _, first) in enumerate(joined):
        j = first - 1
        frame = p.tangent[j]
        center = p.center[j : j + 4].mean(0)
        size = 2 * p.area[j].sqrt()
        r = (p.center - center) / size
        axes = (p.tangent @ frame.T).abs()
        normal = torch.linalg.cross(*frame)
        flat = (r @ normal).abs() < 1e-7
        aligned = (axes.amax(-1) > 1 - 1e-10).all(-1)
        distance = r.norm(dim=-1)
        candidates = torch.where(mask & flat & aligned & (distance > 0.5) & (distance < 6))[0]
        if not len(candidates):
            continue
        xy = r[candidates] @ frame.T
        boxes = (sides[candidates, None] @ axes[candidates]).squeeze(1) / size
        # Flood outward from the parent square. Use only the current
        # frontier and its unvisited neighbours to bound temporary sizes.
        front = xy.new_zeros(1, 2)
        extent = xy.new_ones(1, 2)
        seen = torch.zeros(len(xy), device=xy.device, dtype=torch.bool)
        while len(front):
            todo = (~seen).nonzero().flatten()
            if not len(todo):
                break
            gap = (xy[todo, None] - front).abs() - (boxes[todo, None] + extent) / 2
            attached = (gap.amax(-1).abs() < 1e-6) & (gap.amin(-1) < -1e-6)
            found = todo[attached.any(1)]
            seen[found] = True
            front, extent = xy[found], boxes[found]
        idx = candidates[seen]
        if len(idx):
            # Fade the residual into the usual point moments away from
            # the singularity. This also limits the cost on a large face.
            x = ((6 - distance[idx]) / 2).clamp(0, 1)
            weight = x.square() * (3 - 2 * x)
            yield column, idx, center, sides[idx] / 2, weight


def _rectangle(g, p, receiver, points, idx, origin, half, order):
    """Project two tangent currents and the residual radial distribution.

    For each cell F(x) = (x-origin)/(2π|x-origin|²). Its value at the
    centre is already represented by the magnetic test. Add F(x)-F(c),
    multiplied by the signed wire-end current. All three sources are
    divergence-free in the cell. Integration by parts thus leaves just
    a boundary integral for the scalar potential.
    """
    center, t = p.center[idx], p.tangent[idx]
    u = g.direction[receiver]
    radius = g.radius[receiver]
    k = sinusoidal.K
    x, w = sinusoidal._rule(order, center.device)
    offset = center - origin
    mean = _spread(offset)
    sides = center.new_tensor([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
    edge = sides[:, None, :] + sides.roll(-1, 0)[:, None, :] * x[None, :, None]
    shift = (half[:, None, :] * edge.flatten(0, 1)) @ t
    normal = (sides @ t).repeat_interleave(order, dim=1)
    dl = half[:, [1, 0, 1, 0]].repeat_interleave(order, dim=1) * w.repeat(4)
    radial = _spread(offset[:, None] + shift) - mean[:, None]
    flux = torch.cat(
        (
            sides.repeat_interleave(order, dim=0).expand(len(idx), -1, -1),
            (radial * normal).sum(-1, keepdim=True),
        ),
        2,
    )
    delta = points[:, None, None, :] - (center[:, None] + shift)
    r2 = delta.square().sum(-1) + radius.square()
    r = r2.sqrt()
    grad = (1 + 1j * k * r) * torch.exp(-1j * k * r) * (delta @ u) / (r2 * r)
    value = torch.bmm(grad.transpose(0, 1), (dl[..., None] * flux).to(grad.dtype)).transpose(0, 1)
    # A receiver normal to the sheet has zero vector-potential term.
    tangent = t @ u
    if (
        u.requires_grad
        or torch.autograd.forward_ad.unpack_dual(u).tangent is not None
        or tangent.detach().abs().max() > 1e-12
    ):
        xy = torch.stack(torch.meshgrid(x, x, indexing="ij"), -1).flatten(0, 1)
        shift = (half[:, None, :] * xy) @ t
        da = half.prod(-1, keepdim=True) * (w[:, None] * w).flatten()
        radial = _spread(offset[:, None] + shift) - mean[:, None]
        currents = torch.cat(
            (tangent[:, None].expand(-1, len(xy), -1), (radial @ u)[..., None]), -1
        )
        r = (
            (points[:, None, None, :] - (center[:, None] + shift)).square().sum(-1)
            + radius.square()
        ).sqrt()
        green = k**2 * torch.exp(-1j * k * r) / r
        value = value + torch.bmm(
            green.transpose(0, 1), (da[..., None] * currents).to(green.dtype)
        ).transpose(0, 1)
    return -1j * NEC2.eta / (4 * pi * k) * value


def extend(g, p, regions, rows, points, projected, radial, order):
    """Integrate each regular patch once even when two contacts share it."""
    covered = torch.zeros_like(p.area)
    for column, idx, origin, half, weight in regions:
        # Blend the regular moment once with the largest local weight.
        # Each attached wire adds its own zero-at-centre radial remainder.
        before = covered[idx]
        after = torch.maximum(weight, before)
        increment = (after - before) / torch.where(before < 1, 1 - before, 1.0)
        covered[idx] = after
        for local, row in enumerate(range(rows.start, rows.stop)):
            # Cap memory even for a dense group of very small cells.
            batch = max(1, 262144 // (len(points[local]) * order**2))
            for sl in torch.arange(len(idx), device=idx.device).split(batch):
                take = idx[sl]
                value = _rectangle(g, p, row, points[local], take, origin, half[sl], order)
                regular = value[:, :, :2]
                original = projected[local, :, take]
                projected[local, :, take] = torch.lerp(
                    original, regular, increment[sl, None].to(regular.dtype)
                )
                radial[column][local] = radial[column][local] + value[:, :, 2] @ weight[sl].to(
                    value.dtype
                )
