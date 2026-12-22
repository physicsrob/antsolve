"""Axisymmetric Maxwell solve on a graded half meridian in metres."""

from dataclasses import dataclass
from math import isfinite, pi
from numbers import Integral

import numpy as np
import torch

from .._conventions import ETA
from . import _fronts
from ._types import Field, Section


@dataclass(frozen=True)
class _Rule:
    degree: int
    corner: float  # fraction of the wire radius
    growth: float
    per_wave: int
    pml: int
    reach: float = 1.0


_RULES = (
    _Rule(3, 0.01, 2.7, 10, 9),
    _Rule(3, 0.0015, 2.35, 14, 12),
    _Rule(3, 0.00035, 2.05, 18, 16),
)
_MAX_CELLS = 1024


def _rule(level):
    if isinstance(level, bool) or not isinstance(level, Integral) or not 1 <= level <= len(_RULES):
        raise ValueError("meridian level must be 1, 2 or 3")
    return _RULES[level - 1]


def _edges(stations, radius, k, rule):
    """Grade toward the physical edges and resolve the absorbing layer."""
    wave = 2 * pi / k
    maximum = wave / rule.per_wave
    corner = min(rule.corner * radius, maximum)
    if not 0 < corner <= maximum < np.inf:
        raise ValueError("unresolved meridian scale")

    def grow(start, end):
        edges = [start]
        step = corner
        sign = 1 if start < end else -1
        while abs(end - edges[-1]) > 1.35 * step:
            point = edges[-1] + sign * step
            if point == edges[-1] or len(edges) >= _MAX_CELLS:
                raise ValueError("excessive or unresolved meridian mesh")
            edges.append(point)
            step = min(step * rule.growth, maximum)
        return edges

    # The axis and symmetry plane need no corner grading.
    seq = sorted(set(stations))
    edges = [0.0, *reversed(grow(seq[1], 0.0))]
    for start, end in zip(seq[1:-1], seq[2:], strict=True):
        mid = start + (end - start) / 2
        edges.extend(grow(start, mid)[1:])
        edges.append(mid)
        edges.extend(reversed(grow(end, mid)))
    air = seq[-1] + 0.5 * wave * rule.reach
    edges.extend(grow(seq[-1], air)[1:])
    edges.extend(np.linspace(air, air + 0.6 * wave * rule.reach, rule.pml + 1))
    if len(edges) - 1 > _MAX_CELLS:
        raise ValueError("excessive meridian mesh")
    return np.array(edges), air


def _nodes(edges, degree):
    local = np.arange(degree) / degree
    cells = edges[:-1, None] + np.diff(edges)[:, None] * local
    axis = np.r_[cells.ravel(), edges[-1]]
    if not np.isfinite(axis).all() or not (np.diff(axis) > 0).all():
        raise ValueError("meridian stations too close to resolve")
    return axis


def _grid(section, k, rule):
    if not isfinite(k) or k <= 0:
        raise ValueError("expected a finite positive wavenumber")
    rs = [0.0, section.radius]
    zs = [0.0, section.span / 2, section.length / 2]
    if section.source_radius is not None:
        rs.append(section.source_radius)
    if section.outer:
        rs.extend((section.inner, section.outer))
        zs.extend((section.start, section.end))
    re, air_r = _edges(rs, section.radius, k, rule)
    ze, air_z = _edges(zs, section.radius, k, rule)
    r = _nodes(re, rule.degree)
    cut = np.searchsorted(r, section.radius)
    r = np.insert(r, cut, section.radius)
    z = _nodes(ze, rule.degree)
    return r, z, rule.degree, air_r, air_z


def grid(section: Section, k: float, level: int):
    """Nodal axes, polynomial degree and the starts of the two absorbing layers.

    Duplicate the metal radius in r, inside then outside. Both axes include
    zero. Each element has degree+1 equally spaced nodes including its ends.
    """
    return _grid(section, k, _rule(level))


def _basis(degree, order):
    """Values and derivatives on a unit cell, at Gauss points."""
    grid = np.arange(degree + 1) / degree
    x, w = np.polynomial.legendre.leggauss(order)
    x = (x + 1) / 2
    basis = []
    for i in range(degree + 1):
        poly = np.polynomial.Polynomial.fromroots(np.delete(grid, i))
        basis.append(poly / poly(grid[i]))
    v = np.stack([p(x) for p in basis], axis=1)
    d = np.stack([p.deriv()(x) for p in basis], axis=1)
    return x, w / 2, v, d


def _line(edges, degree, air, radial, *, air_below=0):
    """One-dimensional stiffness and mass, including complex stretching."""
    x, w, v, d = _basis(degree, degree + 4)
    length = np.diff(edges)[:, None]
    physical = edges[:-1, None] + length * x
    t = np.maximum(physical - air, 0) / (edges[-1] - air)
    if air_below:
        t += np.maximum(-physical - air_below, 0) / (-edges[0] - air_below)
    jac = length * (1 - 6j * t**2)
    if radial:
        stretch = physical - 2j * (edges[-1] - air) * t**3
        w = w / stretch
    else:
        w = w[None, :]

    def form(b, weight):
        return (b.T * weight[:, None, :]) @ b

    stiff, mass = form(d, w / jac), form(v, w * jac)
    if radial:
        # Q = O(r^2) at the axis. L_i(u) u/u_i still interpolates at
        # every node i>0 there, with both value and slope zero at u=0.
        u = np.arange(1, degree + 1) / degree
        ax = np.zeros_like(v)
        dx = np.zeros_like(d)
        ax[:, 1:] = v[:, 1:] * x[:, None] / u
        dx[:, 1:] = (v[:, 1:] + d[:, 1:] * x[:, None]) / u
        stiff[0] = form(dx, w[:1] / jac[:1])[0]
        mass[0] = form(ax, w[:1] * jac[:1])[0]
    return stiff, mass


def _connect(section, r, z, p):
    """Element connectivity and a map back to the two physical traces."""
    cut = np.searchsorted(r, section.radius)
    labels = np.arange(len(r) * len(z)).reshape(len(r), len(z))
    labels[0] = 0
    gap, tip = section.span / 2, section.length / 2
    solid = section.source_radius is not None
    air = z >= tip
    if solid:
        air |= z <= gap
        labels[: cut + 1, (gap < z) & (z < tip)] = 0
    labels[cut, air] = labels[cut + 1, air]
    re = np.delete(r, cut)[::p]
    ze = z[::p]
    ir = np.arange(len(re) - 1) * p + (re[:-1] >= section.radius)
    iz = np.arange(len(ze) - 1) * p
    node = np.arange(p + 1)
    rows = ir[:, None] + node
    cols = iz[:, None] + node
    cells = labels[rows[:, None, :, None], cols[None, :, None, :]]
    if solid:
        metal = (re[1:] <= section.radius)[:, None] & ((ze[:-1] >= gap) & (ze[1:] <= tip))
        cells[metal] = 0
    return re, ze, labels, cells.reshape(len(ir), len(iz), -1)


def _product(radial, axial):
    """Kronecker product on each pair of 1D cells, with z varying first."""
    size = radial.shape[-1] * axial.shape[-1]
    return np.einsum("rij,zkl->rzikjl", radial, axial).reshape(-1, size, size)


class _Elements:
    def __init__(self, section, k, re, ze, degree, air_r, air_z, epsilon, *, air_below=0):
        radial = (re[:-1] >= section.inner) & (re[1:] <= section.outer)
        axial = (ze[:-1] >= section.start) & (ze[1:] <= section.end)
        self.coat = radial[:, None] & axial
        if self.coat.any():
            # A local wave over a cubic cell has interpolation remainder
            # bounded by |k_material h|^4 / (24*81) times its peak. Use
            # the complex magnitude so this also limits attenuation.
            h = max(np.diff(re)[radial].max(), np.diff(ze)[axial].max())
            size = k * h * np.sqrt(epsilon.detach().abs().item())
            if not size <= pi / 2:
                raise ValueError(
                    f"jacket cell width {h:.5g} m is too large for the material "
                    f"(|k_material| h = {size:.4g}, limit pi/2). Increase the mesh "
                    "level. If level 3 fails, this jacket is unresolved."
                )
        self.kr, self.mr = _line(re, degree, air_r, True)
        self.kz, self.mz = _line(ze, degree, air_z, False, air_below=air_below)
        self.k = k
        self.inverse = 1 / epsilon

    def __call__(self, r, z):
        # Only cells occupied by the jacket depend on epsilon. Keep the
        # same interface and derivative when epsilon is exactly one.
        stiff = _product(self.kr[r], self.mz[z]) + _product(self.mr[r], self.kz[z])
        mass = self.k**2 * _product(self.mr[r], self.mz[z])
        mask = self.coat[r, z].ravel()
        if mask.any():
            # Apply the material directly to avoid subtracting two nearly
            # equal stiffnesses at high contrast.
            weight = torch.where(torch.from_numpy(mask), self.inverse, 1.0)
            return torch.from_numpy(stiff) * weight[:, None, None] - torch.from_numpy(mass)
        return torch.from_numpy(stiff - mass)

    def residual(self, cells, u, rhs, *, boundary=None):
        """Check the original equations independently of the Schur complements."""
        err = -rhs
        if boundary is not None:
            port, operator = boundary
            idx = torch.from_numpy(port)
            err.index_add_(0, idx, operator @ u[idx])
        for i in range(0, cells.shape[0], 6):
            for j in range(0, cells.shape[1], 6):
                r, z = slice(i, i + 6), slice(j, j + 6)
                idx = torch.from_numpy(cells[r, z].reshape(-1, cells.shape[-1]))
                value = self(r, z) @ u[idx].unsqueeze(-1)
                err.index_add_(0, idx.reshape(-1), value.reshape(-1))
        return (torch.linalg.vector_norm(err[1:]) / torch.linalg.vector_norm(rhs)).item()


def _energy(coat, p, re, ze, cells, q):
    """Positive jacket stiffness form by integrating both gradient components."""
    ir, iz = np.nonzero(coat)
    if not len(ir):
        return q.real.new_zeros(())
    # This independent rule needs no subtraction of nearly equal nodal
    # energies and never evaluates in the absorbing layer or at the axis.
    x, w, v, d = _basis(p, p + 3)
    v, d = (torch.from_numpy(y.astype(complex)) for y in (v, d))
    total = q.real.new_zeros(())
    for offset in range(0, len(ir), 64):
        i, j = ir[offset : offset + 64], iz[offset : offset + 64]
        data = q[torch.from_numpy(cells[i, j])].reshape(-1, p + 1, p + 1)
        dr, dz = (re[i + 1] - re[i])[:, None, None], (ze[j + 1] - ze[j])[:, None, None]
        weight = w[:, None] * w / (re[i, None, None] + dr * x[:, None])
        for gradient, scale in ((d @ data @ v.T, dz / dr), (v @ data @ d.T, dr / dz)):
            total = total + (gradient.abs().square() * torch.from_numpy(weight * scale)).sum()
    return total


def _check_power(current, heat):
    """Necessary passive bounds for the normalized 1 V peak solution."""
    value, watts = current.detach().item(), heat.detach().item()
    supplied = 0.5 * value.real
    if not isfinite(abs(value)) or not isfinite(watts) or supplied < 0 or watts < 0:
        raise ArithmeticError("nonfinite or negative meridian power. Check geometry and resolution")
    # Allow the 0.1% power comparison budget, plus roundoff proportional
    # to apparent power when the load is almost entirely reactive.
    tolerance = 1e-3 * supplied + 64 * np.finfo(float).eps * (0.5 * abs(value))
    if watts > supplied + tolerance:
        raise ArithmeticError(
            "jacket heat exceeds supplied power. Refine the mesh and check the geometry"
        )


def _solve(section, k, epsilon, rule, limit_bytes, max_matrix_bytes):
    from . import _feed

    r, z, p, air_r, air_z = _grid(section, k, rule)
    base = _fronts.preflight((len(r), len(z)), p, limit_bytes, max_matrix_bytes)
    re, ze, labels, cells = _connect(section, r, z, p)
    elements = _Elements(section, k, re, ze, p, air_r, air_z, epsilon)
    original = torch.from_numpy(_feed.source(section, k, r, z, p))
    dofs = torch.from_numpy(labels)
    rhs = original.new_zeros(original.numel()).index_add_(0, dofs.ravel(), original.ravel())
    u = _fronts.solve(cells, rhs, elements, base, limit_bytes, max_matrix_bytes)
    with torch.no_grad():
        residual = elements.residual(cells, u.detach(), rhs)
    if not residual <= 1e-4:
        raise ArithmeticError(
            f"unresolved meridian equations (relative residual {residual:.3g}). "
            "Check for nearly coincident jacket, feed or tip boundaries."
        )
    field, current = _feed.normalize(section, k, u[dofs], original, r=r)
    energy = _energy(elements.coat, p, re, ze, cells, field.ravel())
    heat = (1 / epsilon).imag * energy * (ETA / (2 * pi * k))
    _check_power(current, heat)
    return Field(section, k, p, r, z, air_r, air_z, field, current, heat, residual)


def solve(
    section: Section,
    k: float,
    epsilon: torch.Tensor,
    level: int,
    limit_bytes: int,
    *,
    max_matrix_bytes=None,
) -> Field:
    """Solve a validated straight section on an upper half-plane at one volt peak."""
    return _solve(section, k, epsilon, _rule(level), limit_bytes, max_matrix_bytes)
