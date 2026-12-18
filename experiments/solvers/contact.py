"""Electric testing of the four children and the PCINT junction current."""

from math import ceil, pi

import torch

from experiments.galerkin import sinusoidal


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
