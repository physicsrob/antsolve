"""Divergence-free polarization in a homogeneous, conformal annulus.

The two charge sheets use the divergence basis from round.triplets. In
the interior use coordinates s, phi, l=log(r/a) and h=1−r κ·n. Write

    2π r h (P_r, P_phi) = (F, H),        2π r P_s = a η_r w,
    F = f − a η w',      η = (r²−a²)/(b²−a²),   ∂_phi H = −∂_l f.

The mean of f is u. For higher harmonics f interpolates u and v on the
two cylinders with the exact transverse Laplace profiles. The continuous
axial flux w vanishes at the two open rims. Its derivative transfers
charge between rings. There are no volume charges or annular end charges
in this trial space. The only bound charges, in ds dphi/(2π), are −u
and F(b). In particular they have zero net integral on the whole tube.
"""

from math import acosh, ceil, pi

import numpy as np
import torch


def sizes(tube):
    """Number of charge shapes on one sheet and polarization variables."""
    p, n = 2 * tube.m + 1, tube.panels
    return (p + 1) * n, 2 * p * n + (n - 1) * p + n


def _indices(tube):
    """Mean radial flux, symmetric and antisymmetric traces, mean slope, axial fluxes."""
    p, n = 2 * tube.m + 1, tube.panels
    offset = 2 * p * n
    interior = offset + np.arange((n - 1) * p).reshape(n - 1, p)
    nodes = np.pad(interior, ((1, 1), (0, 0)), constant_values=-1)
    bubbles = offset + interior.size + np.arange(n)
    return np.column_stack((np.arange(offset).reshape(n, 2 * p), nodes[:-1], nodes[1:], bubbles))


def trace(tube):
    """Bound charge lift. Use the same through-current on both sides of a cut."""
    d, count = sizes(tube)
    p = 2 * tube.m + 1
    rows = np.arange(d).reshape(-1, p + 1)
    col = _indices(tube)
    x = np.zeros((2 * d, count), dtype=np.float64)
    x[rows[:, :p], col[:, :p]] = -1
    x[rows[:, 1:p], col[:, p : 2 * p - 1]] = 1
    x[rows[:, p], col[:, 2 * p - 1]] = -1
    x[d + rows[:, :p], col[:, :p]] = 1
    x[d + rows[:, 1:p], col[:, p : 2 * p - 1]] = 1
    x[d + rows[:, p], col[:, 2 * p - 1]] = 1
    factor = tube.a / tube.length
    x[d + rows[1:, :p], col[1:, 2 * p : 3 * p]] = factor[1:, None]
    x[d + rows[:-1, :p], col[:-1, 3 * p : 4 * p]] = -factor[:-1, None]
    x[d + rows[:, p], col[:, -1]] = -4 * factor
    return torch.from_numpy(x)


def _angles(m, curve, radius):
    # The trapezoidal error for 1/h decays as exp(−N acosh(1/(r |κ|))).
    bend = np.hypot(*curve) * radius
    if bend >= 1:
        raise ValueError("jacket outer radius must be smaller than the bend radius")
    extra = max(3, ceil(36 / acosh(1 / bend))) if bend else 3
    if extra > 256:
        raise ValueError("inside of the jacket bend is too tight to resolve")
    return 2 * m + extra


def workspace(tube, radius, order):
    """Allow for transverse tables retained by the radius derivative."""
    from .assembly import live

    p = 2 * tube.m + 1
    radii = max(12, 2 * tube.m + 4, order)
    groups = np.unique(tube.curvature, axis=0)
    counts = [_angles(tube.m, x, radius.item()) for x in groups]
    angular = sum(counts) if live(radius) else max(counts)
    sections = 8 * radii * angular * (3 * p - 1) * 8
    panels = 8 * (4 * p + 1) ** 2 * tube.panels * 16
    return sections + panels


def _fourier(m, curve, radius):
    """Angular basis and curvature projected on each unit radial direction."""
    n = _angles(m, curve, radius)
    angle = np.arange(n) * (2 * pi / n)
    phase = angle[:, None] * np.arange(1, m + 1)
    pairs = np.stack((np.cos(phase), np.sin(phase)), axis=2).reshape(n, 2 * m)
    harmonics = np.column_stack((np.ones(n), pairs))
    curvature = curve[0] * np.cos(angle) + curve[1] * np.sin(angle)
    return torch.from_numpy(harmonics), torch.from_numpy(curvature)


def _section(tube, outer, curve, order):
    """Grams for transverse traces and a w', then w at one axial station."""
    a, m = tube.a, tube.m
    basis, projected = _fourier(m, curve, outer.item())
    x, g = np.polynomial.legendre.leggauss(max(12, 2 * m + 4, order))
    thickness = torch.log1p((outer - a) / a)
    rho = torch.from_numpy((1 + x) * 0.5) * thickness
    scale = torch.from_numpy(g) * (thickness / (4 * pi * len(basis)))
    exp = torch.exp(rho)
    h = 1 - (a * exp)[:, None] * projected
    denom = torch.expm1(2 * thickness)
    eta = torch.expm1(2 * rho) / denom
    # a * dη/dr is dimensionless. The physical w carries one factor of a.
    axial = 2 * exp / denom

    # Construct columns giving the actual radial and hoop components at
    # every integration point. For cos(nφ) the primitive of -cos(nφ) is
    # -sin(nφ)/n. The missing n in the factors below cancels ∂_l.
    shape = (len(rho), len(basis), 1)
    one = outer.new_ones(shape)
    n = torch.from_numpy(np.repeat(np.arange(1, m + 1, dtype=float), 2))
    # Even and odd profiles in log radius have traces (1,1) and
    # (−1,1). Separate them before integration. The conventional
    # endpoint basis loses its smaller energy as O(log(b/a)²).
    half = n * thickness * 0.5
    x = n * rho[:, None] - half
    nonuniform = basis[None, :, 1:]
    primitive = torch.stack((-basis[:, 2::2], basis[:, 1::2]), -1).flatten(1)
    f = torch.cat(
        (
            one,
            nonuniform * (torch.cosh(x) / torch.cosh(half))[:, None, :],
            nonuniform * (torch.sinh(x) / torch.sinh(half))[:, None, :],
            -eta[:, None, None] * basis,
        ),
        -1,
    )
    hoop = torch.cat(
        (
            torch.zeros_like(one),
            primitive * (torch.sinh(x) / torch.cosh(half))[:, None, :],
            primitive * (torch.cosh(x) / torch.sinh(half))[:, None, :],
            torch.zeros_like(f[:, :, : 2 * m + 1]),
        ),
        -1,
    )
    weight = scale[:, None, None] / h[:, :, None]

    def gram(values):
        return values.flatten(0, 1).T @ (weight * values).flatten(0, 1)

    longitudinal = (scale * axial.square()) @ h
    return gram(f) + gram(hoop), basis.T @ (longitudinal[:, None] * basis)


def _station(p, scale, t):
    """Maps from panel coefficients at a fixed normalized axial coordinate."""
    cross = np.zeros((len(scale), 3 * p - 1, 4 * p + 1))
    cross[:, : 2 * p - 1, : 2 * p - 1] = np.eye(2 * p - 1)
    cross[:, 0, 2 * p - 1] = 1 - 2 * t
    change = scale[:, None, None] * np.eye(p)
    cross[:, -p:, 2 * p : 3 * p] = -change
    cross[:, -p:, 3 * p : 4 * p] = change
    cross[:, -p, -1] = 4 * (1 - 2 * t) * scale
    axial = np.zeros((p, 4 * p + 1))
    axial[:, 2 * p : 3 * p] = (1 - t) * np.eye(p)
    axial[:, 3 * p : 4 * p] = t * np.eye(p)
    axial[0, -1] = 4 * t * (1 - t)
    return torch.from_numpy(cross), torch.from_numpy(axial)


def material(tube, outer, *, order=10):
    """Integral of P·P over jacket volume. The permittivity factor is separate."""
    _, count = sizes(tube)
    p = 2 * tube.m + 1
    curves, inverse = np.unique(tube.curvature, axis=0, return_inverse=True)
    sections = [_section(tube, outer, curve, order) for curve in curves]
    group = torch.from_numpy(inverse.reshape(-1))
    transverse, axial = (torch.stack(x)[group] for x in zip(*sections, strict=True))
    # Three points integrate the squared quadratic flux exactly.
    x, g = np.polynomial.legendre.leggauss(3)
    block = 0.0
    for t, weight in zip((1 + x) / 2, g / 2, strict=True):
        tr, ax = _station(p, tube.a / tube.length, t)
        block = block + weight * (tr.mT @ transverse @ tr + ax.T @ axial @ ax)
    block = block * torch.from_numpy(tube.length.copy())[:, None, None]
    col = _indices(tube)
    row, col = np.broadcast_arrays(col[:, :, None], col[:, None, :])
    inside = (row >= 0) & (col >= 0)
    indices = torch.from_numpy((row * count + col)[inside])
    values = block.flatten()[torch.from_numpy(np.flatnonzero(inside))]
    result = outer.new_zeros(count * count).index_add(0, indices, values)
    result = result.reshape(count, count)
    return (result + result.T) * 0.5
