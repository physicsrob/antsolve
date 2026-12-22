"""Outgoing fields from the source-free part of the meridian.

For exp(+jωt), write Q = 2πr H_phi and v = r J1(k r sinθ) cos(k z cosθ).
The Green identity for the azimuthal magnetic field gives

    F_theta = j eta/(2π) ∫ (Q grad v - v grad Q) · n dl/r

on an enclosing contour in the upper meridian. A smooth taper across
vacuum averages contours. Integrating by parts moves all derivatives
onto known functions, so no normal derivative of the finite element
solution is taken at a grid line. The two products separate in r and z.
"""

from dataclasses import dataclass
from math import ceil, pi
from numbers import Integral

import numpy as np
import torch

from .._conventions import ETA, _shape, _tensor
from ._meridian import _basis
from ._types import Field


@dataclass(frozen=True)
class _Axis:
    points: torch.Tensor
    window: torch.Tensor
    slope: torch.Tensor
    curvature: torch.Tensor
    basis: torch.Tensor
    index: torch.Tensor
    count: int
    offset: int

    def moment(self, values):
        """Integrate functions against every nodal basis on this axis."""
        local = (values.unsqueeze(-2) @ self.basis.to(values.dtype)).flatten(1)
        return local.new_zeros((len(local), self.count)).index_add(1, self.index, local)


def _axis(nodes, degree, start, stop, *, radial, air_below=0):
    end = np.searchsorted(nodes, stop)
    if end >= len(nodes) or nodes[end] != stop or not 0 < start < stop:
        raise ValueError("expected a vacuum margin ending at a grid station")
    offset = int(np.searchsorted(nodes, -air_below)) if air_below else 0
    # Separate traces meet at the dipole radius or at the disk plane.
    active = np.arange(offset, end + 1)
    parts = np.split(active, np.flatnonzero(np.diff(nodes[active]) == 0) + 1)
    if len(parts) > 2 or any((len(a) - 1) % degree for a in parts):
        raise ValueError("inconsistent element end points on the meridian")
    first = np.concatenate([a[:-1:degree] for a in parts])
    index = first[:, None] + np.arange(degree + 1)
    left = nodes[first, None]
    h = nodes[first + degree, None] - left
    if not np.all(h > 0) or not (nodes[first] == start).any():
        raise ValueError("the exterior must start on an element boundary")
    u, w, shape, _ = _basis(degree, degree + 6)
    basis = h[:, :, None] * (w[:, None] * shape)[None]
    if radial:
        # The axis element enforces Q=O(r²). Its first coefficient is zero.
        ref = np.arange(1, degree + 1) / degree
        basis[0, :, 0] = 0
        basis[0, :, 1:] *= u[:, None] / ref
    x = left + h * u
    width = stop - start
    if air_below:
        # The lower vacuum starts at z=0. A negative width gives the
        # signed derivative with respect to the same z on both sides.
        width = np.where(x < 0, -air_below, width)
        start = np.where(x < 0, 0.0, start)
    t = np.clip((x - start) / width, 0.0, 1.0)
    window = 1 - t**3 * (10 - 15 * t + 6 * t * t)
    slope = -30 * t * t * (1 - t) ** 2 / width
    curvature = -60 * t * (1 - t) * (1 - 2 * t) / width**2
    return _Axis(
        *(
            torch.from_numpy(a)
            for a in (x, window, slope, curvature, basis, index.ravel() - offset)
        ),
        int(end) + 1 - offset,
        offset,
    )


def _bessel(x, max_argument):
    """J0(x) and J1(x)/x including x=0, from the azimuthal integrals."""
    # By symmetry use only the first quadrant. Midpoints cancel Fourier
    # orders below 4*n, except the mean. Weighting by sin² gives J1(x)/x.
    n = 10 + ceil(max_argument / 2)
    angles = (np.arange(n) + 0.5) * (pi / (2 * n))
    j0 = torch.zeros_like(x)
    j1x = torch.zeros_like(x)
    for a, b in zip(np.cos(angles), np.sin(angles) ** 2, strict=True):
        wave = torch.cos(x * float(a))
        j0.add_(wave)
        j1x.add_(wave, alpha=float(b))
    return j0 / n, j1x / n


def _amplitude(field, sine, mu):
    """F_theta / sin(theta), with the finite axial limit already taken."""
    q, k, g = field.q, field.k, field.section
    if (
        q.shape != (len(field.r), len(field.z))
        or q.dtype != torch.complex128
        or q.device.type != "cpu"
        or q.layout != torch.strided
    ):
        raise ValueError("expected a complex128 meridian on the CPU")
    r = _axis(field.r, field.degree, max(g.radius, g.outer), field.air_r, radial=True)
    z = _axis(
        field.z, field.degree, g.length / 2, field.air_z, radial=False, air_below=field.air_below
    )
    q = q[: r.count, z.offset : z.offset + z.count]
    # Retained data for backward are two pairs of complex nodal weights.
    if q.requires_grad and torch.is_grad_enabled() and len(mu) * (r.count + z.count) > 2**22:
        raise MemoryError("split the observation directions to limit gradient storage")
    size = max(1, 131072 // max(r.points.numel(), z.points.numel()))
    rows = []
    for st, ct in zip(sine.split(size), mu.split(size), strict=True):
        kr = k * r.points
        j0, j1x = _bessel(kr * st[:, None, None], k * field.air_r)
        phase = (k * z.points) * ct[:, None, None]
        if field.air_below:
            # A finite disk has no image symmetry. Use both half-spaces
            # and half the full exponential instead of its even part.
            c = 0.5 * torch.exp(1j * phase)
            s = -1j * c
        else:
            c, s = torch.cos(phase), torch.sin(phase)

        # For taper a(r)b(z), integrate -Q [2 grad(ab)·grad(v)/r
        # + v div(grad(ab)/r)] / sin(theta) over the physical half-domain.
        ra = r.moment(-k * (2 * r.slope * j0 + (r.points * r.curvature - r.slope) * j1x))
        rb = r.moment(r.window * kr * j1x)
        za = z.moment(z.window * c)
        zb = z.moment(2 * k * ct[:, None, None] * z.slope * s - z.curvature * c)
        first = (ra.to(q.dtype) @ q) * za.to(q.dtype)
        second = (rb.to(q.dtype) @ q) * zb.to(q.dtype)
        rows.append((first + second).sum(dim=1))
    result = (1j * ETA / (2 * pi)) * torch.cat(rows)
    if not torch.isfinite(result).all():
        raise ArithmeticError("nonfinite outgoing meridian field")
    return result


def _fixed(directions):
    n = _tensor(directions, "directions", real=True)
    if n.requires_grad or torch.autograd.forward_ad.unpack_dual(n).tangent is not None:
        raise ValueError("meridian radiation requires fixed observation directions")
    if not torch.isfinite(n).all() or ((n.square().sum(-1) - 1).abs() > 1e-9).any():
        raise ValueError("expected finite unit observation directions")
    return n


def far(field: Field, directions) -> torch.Tensor:
    """Cartesian r exp(+jkr) E in volts for fixed unit observation directions."""
    shape = _shape(directions, "directions")
    if len(shape) != 2 or shape[1] != 3 or not shape[0]:
        raise ValueError("expected a nonempty array of unit Cartesian directions")
    if shape[0] > 2**20:
        raise MemoryError("split the observation directions to limit allocation")
    if isinstance(directions, (list, tuple)) and len(directions) > 1024:
        # Conversion preserves individual live scalar tensors. Limit the
        # number of intermediate tensor objects when input is a long list.
        n = torch.cat([_fixed(directions[i : i + 1024]) for i in range(0, len(directions), 1024)])
    else:
        n = _fixed(directions)
    transverse = n[:, :2].square().sum(1)
    mu = n[:, 2]
    scale = _amplitude(field, transverse.sqrt(), mu)
    if field.air_below == 0:
        scale = torch.where(mu < 0, 0.0, scale)
    # sin(theta) e_theta has no azimuthal ambiguity on the axis.
    return scale[:, None] * torch.cat((n[:, :2] * mu[:, None], -transverse[:, None]), dim=1)


def radiated(field: Field, order: int = 16) -> torch.Tensor:
    """Peak-phasor radiated power in watts from the integrated far field."""
    if isinstance(order, bool) or not isinstance(order, Integral) or not 2 <= order <= 128:
        raise ValueError("power quadrature needs an integer order from 2 through 128")
    x, w = np.polynomial.legendre.leggauss(int(order))
    mu = (1 + x) / 2
    # Intensity includes exp(j k n·(x1-x2)). Bound the phase change for
    # every pair of physical sources by half a cycle per angular interval.
    edges = np.r_[0, mu, 1]
    g = field.section
    axial = g.length * np.diff(edges)
    radial = -2 * max(g.outer, g.radius) * np.diff(np.sqrt(1 - edges**2))
    if np.max(field.k * (axial + radial)) > pi:
        if order == 128:
            raise ValueError("radiation pattern too large electrically for order 128")
        raise ValueError(
            "increase the radiation quadrature order (up to 128) for this electrical size"
        )
    mu = torch.from_numpy(mu)
    if field.air_below:
        mu = torch.cat((mu, -mu))
    s2 = 1 - mu.square()
    strength = _amplitude(field, s2.sqrt(), mu).abs().square() * s2
    if field.air_below:
        strength = strength.reshape(2, -1).mean(dim=0)
    elif field.air_below == 0:
        strength = strength / 2
    power = (pi / ETA) * (torch.from_numpy(w) @ strength)
    if not torch.isfinite(power):
        raise ArithmeticError("nonfinite integrated radiated power")
    return power
