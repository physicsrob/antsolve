"""Quadrature across Sommerfeld table interpolation stencils."""

import torch

from ...kernels.somnec.table import DR, DT, NR, NT, R0, T0
from ..sinusoidal import _rule
from .windows import intersections, roots


def _boundaries(origin, step, size):
    starts = set(origin)
    for base, dx, n in zip(origin, step, size):
        for k in range(3, n - 1, 3):
            # Stencils advance by three cells, with the final one clamped.
            if k - 3 < n - 4:
                starts.add(base + k * dx)
    return tuple(sorted(set(round(z, 12) for z in starts if z > 0)))


_RADII = _boundaries(R0, DR, NR)
_ANGLES = _boundaries(T0, DT, NT)


def _spheres(d, u, h, extra):
    gap = h.new_tensor(_RADII).square() - extra
    return intersections(d[:, None], u[:, None], gap, h[:, None])


def _stencils(d, u, h, extra=0.0):
    """Source cuts on the shifted ray, or receiver estimates at a source end."""
    theta = h.new_tensor(_ANGLES).tan().square()

    def cone(v, offset=0.0):
        return v[:, 2:] - theta * (v[:, :2].sum(-1, keepdim=True) + offset)

    angular = roots(cone(u.square()), cone(d * u), cone(d.square(), extra), h[:, None])
    return torch.cat((*_spheres(d, u, h, extra), *angular), dim=1)


def receiver_cuts(image, normal, rate):
    """Grade the outer integral where a source panel appears or disappears.

    The normal shift adds a² to squared distance. At a source end the
    resulting sphere cuts are exact off axis. Cone cuts predict the switch
    using the unshifted height, exact for a horizontal displacement. The
    inner integration always uses the actual shifted ray.
    """
    d, u, v, S, T, a, _ = image
    extra = a[:, None].square()
    end = T[:, None] * v
    # At tangency only the perpendicular foot on the finite line matters.
    s = torch.cat(_spheres(normal, rate, S, extra), dim=1)
    foot = (v * d).sum(-1, keepdim=True) + (v * u).sum(-1, keepdim=True) * s
    tangent = torch.where(foot.abs() < T[:, None], s, S[:, None])
    cuts = torch.cat(
        (tangent, _stencils(d + end, u, S, extra), _stencils(d - end, u, S, extra)), dim=1
    )
    # Beyond the table, the lumped Norton ray has no source panels.
    r2 = d.square().sum(-1, keepdim=True) + cuts * (2 * (d * u).sum(-1, keepdim=True) + cuts)
    return torch.where(r2 <= 0.95, cuts, S[:, None])


def _panels(d, u, h):
    cuts = _stencils(d, u, h)
    x = torch.cat((-h[:, None], cuts, h[:, None]), 1).sort(1).values
    i, j = (x[:, 1:] > x[:, :-1]).nonzero(as_tuple=True)
    low, high = x[i, j], x[i, j + 1]
    mid, half = (low + high) / 2, (high - low) / 2
    d, u = d.detach(), u.detach()
    speed = u[:, :2].square().sum(-1)
    panels = []
    while len(i):
        r = d[i] + mid.detach()[:, None] * u[i]
        width = half.detach().square()
        rho2 = r[:, :2].square().sum(-1)
        split = (width > 0.25 * r.square().sum(-1)) | (width * speed[i] > 0.25 * (rho2 + 1e-24))
        panels.append((i[~split], mid[~split], half[~split]))
        m, h = mid[split], half[split] / 2
        if (m + h == m).any():
            raise ArithmeticError("Sommerfeld panel below floating-point resolution")
        mid, half, i = torch.cat((m - h, m + h)), h.repeat(2), i[split].repeat(2)
    return tuple(torch.cat(col) for col in zip(*panels))


def integrate(shifted, v, length, sample, *, order):
    """Integrate on the true source. All displacement and length units are wavelengths."""
    i, m, h = _panels(shifted, -v, length / 2)
    x, w = _rule(order, shifted.device)
    values = []
    for rows in torch.arange(len(i), device=i.device).split(32768 // order):
        t = m[rows, None] + h[rows, None] * x
        y = sample(i[rows].repeat_interleave(order), t.flatten()).view(len(rows), order, 3, 3)
        values.append(torch.sum(y * w[None, :, None, None], 1) * h[rows, None, None])
    data = torch.cat(values)
    return data.new_zeros(len(length), 3, 3).index_add(0, i, data)
