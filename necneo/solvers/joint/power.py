"""Independent power measurements in free space using peak phasors.

Angular integration uses the coherent field of all supplied bodies.
Local flux is positive into the box, so a radiating source by itself gives
a negative reading. The two integrals use independent sampling surfaces.
Always check the effect of increasing the quadrature order.
"""

from math import pi
from numbers import Integral

import numpy as np
import torch

from . import fields, mesh, solid
from .types import ETA, Currents


def _order(n):
    if isinstance(n, bool) or not isinstance(n, Integral) or not 2 <= n <= 128:
        raise ValueError("power quadrature needs an integer order from 2 through 128")
    return int(n)


def _finite(watts):
    if not torch.isfinite(watts):
        raise ArithmeticError("nonfinite integrated power")
    return watts


def radiated(currents: tuple[Currents, ...], k: float, *, order: int = 16) -> torch.Tensor:
    """Outgoing power in W from the complete electric and magnetic sources.

    Use n Gauss nodes in cos(theta) and 2n equally spaced azimuths.
    A translation of one object changes its phase relative to the others.
    Summing their individual intensities would omit this interference.
    """
    n = _order(order)
    z, w = np.polynomial.legendre.leggauss(n)
    z = np.repeat(z, 2 * n)
    phi = np.tile(np.arange(2 * n) * (pi / n), n)
    r = np.sqrt(1 - z * z)
    directions = np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
    field = fields.far(currents, k, torch.from_numpy(directions))
    intensity = field.abs().square().sum(-1).reshape(n, 2 * n)
    return _finite((torch.from_numpy(w) @ intensity.sum(1)) * (pi / (2 * ETA * n)))


def absorbed(
    currents: tuple[Currents, ...],
    k: float,
    *,
    order: int = 16,
    incident: torch.Tensor | None = None,
) -> torch.Tensor:
    """Absorption in W by one dielectric, from extinction minus scattering.

    Supply the solid last. Its incident vector is the tested [E, ETA H]
    due to external illumination and *all* solved metal currents, including
    any plate. With u = [J, M/ETA], extinction is Re(u^H incident)/2.
    This is physical work, with conjugation on both kinds of current.
    Retain signed residuals even in the lossless case.
    """
    _order(order)
    if not currents or any(body.m is not None for body in currents[:-1]):
        raise ValueError("expected metal currents and at most one dielectric last")
    body = currents[-1]
    if body.m is None:
        if incident is not None:
            raise ValueError("only a dielectric has a tested incident vector")
        return body.j.real.new_zeros(())
    u = torch.cat((body.j, body.m))
    if (
        not isinstance(incident, torch.Tensor)
        or incident.shape != u.shape
        or incident.dtype != torch.complex128
        or incident.device.type != "cpu"
    ):
        raise ValueError("supply the tested dielectric incident vector as complex128 on CPU")
    extinction = torch.vdot(u, incident).real / 2
    return _finite(extinction - radiated((body,), k, order=order))


def _box(currents, center, half):
    c = mesh.coordinates(center, name="flux center")
    h = mesh.coordinates(half, name="flux half-width")
    if c.shape != (3,) or h.shape != () or h <= 0:
        raise ValueError("give a Cartesian center and positive scalar half-width")
    h = h.item()
    with np.errstate(over="ignore"):
        lo, hi = c - h, c + h
    if not np.isfinite([lo, hi]).all() or not ((lo < c) & (c < hi)).all() or not 0 < h * h < np.inf:
        raise ValueError("flux box must be finite and resolvable")
    # Sampling only the Gauss nodes could miss a wire piercing a face.
    shell = None
    for body in currents:
        if fields._live(body.shift):
            raise ValueError("flux requires fixed shifts or torch.no_grad()")
        offset = body.shift.detach().numpy() - c
        xyz = body.surface.points + offset
        tol = 32 * np.finfo(float).eps * max(h, abs(c).max(), abs(xyz).max(), abs(offset).max())
        if (
            (np.abs(xyz) < h - tol).all()
            or (xyz.min(0) > h + tol).any()
            or (xyz.max(0) < -h - tol).any()
        ):
            continue
        if shell is None:
            shell = solid.cube((0, 0, 0), 2 * h, 1)
        mesh.check_separation(shell, body.surface, offset, closed=body.m is not None)
    return c, h


def flux(
    currents: tuple[Currents, ...],
    k: float,
    center,
    half: float,
    *,
    order: int = 8,
    plane_wave=None,
) -> torch.Tensor:
    """Signed inward real power in W through a cube in air.

    Use n × n Gauss points per face. Give the center and half-width in
    metres. To measure heat, enclose only the intact dielectric and keep
    all six faces clear of the surrounding metal. For reception, include
    the incident plane wave as (arrival direction, E at the origin).
    Use torch.no_grad() for this forward diagnostic with live currents.
    """
    n = _order(order)
    center, half = _box(currents, center, half)
    x, weights = np.polynomial.legendre.leggauss(n)
    tile = np.stack(np.meshgrid([1.0], x, x, indexing="ij"), axis=-1).reshape(-1, 3)
    normals = np.eye(3)
    points, areas = [], []
    area = np.outer(weights, weights).reshape(-1, 1) * half**2
    for axis in range(3):
        for sign in (-1, 1):
            points.append(center + sign * half * np.roll(tile, axis, axis=1))
            areas.append(sign * area * normals[axis])
    xyz = torch.from_numpy(np.vstack(points))
    if plane_wave is not None:
        direction, e0 = fields.wave(*plane_wave)
        if fields._live(direction) or fields._live(e0):
            raise ValueError("flux requires fixed wave inputs or torch.no_grad()")
    electric, magnetic = fields.near(currents, k, xyz)
    if plane_wave is not None:
        h0 = torch.linalg.cross(-direction.to(e0.dtype), e0) / ETA
        phase = torch.exp(1j * k * (xyz @ direction))[:, None]
        electric = electric + phase * e0
        magnetic = magnetic + phase * h0
    poynting = torch.linalg.cross(electric, magnetic.conj(), dim=-1).real / 2
    return _finite(-(poynting * torch.from_numpy(np.vstack(areas))).sum())
